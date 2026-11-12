#!/usr/bin/env python3
"""Decompress FASTQ with the standard library and feed the C++ mapper."""
import gzip
import pathlib
import subprocess
import sys
import tempfile


def batches(handles):
    buffer = []
    count = 0
    while True:
        names = [handle.readline() for handle in handles]
        if not names[0]:
            if any(names):
                raise ValueError('paired FASTQ files have different record counts')
            break
        for handle, name in zip(handles, names):
            seq = handle.readline()
            plus = handle.readline()
            qual = handle.readline()
            if not name.startswith(b'@') or not plus.startswith(b'+') or not qual:
                raise ValueError('incomplete FASTQ record')
            buffer.extend((name, seq, qual))
        count += 1
        if count % 512 == 0:
            yield b''.join(buffer)
            buffer = []
    if buffer:
        yield b''.join(buffer)


def main():
    ref, manifest, out, threads = sys.argv[1:]
    if int(threads) < 1:
        raise ValueError('threads must be positive')
    manifest = pathlib.Path(manifest).resolve()
    with manifest.open() as handle:
        header = handle.readline().rstrip().split('\t')
        row = dict(zip(header, handle.readline().rstrip().split('\t')))
    tech = row['tech']
    if tech not in ('illumina', 'ont', 'hifi'):
        raise ValueError('unknown sequencing technology: ' + tech)
    paths = [manifest.parent / name for name in row['files'].split(',')]
    if len(paths) != (2 if tech == 'illumina' else 1):
        raise ValueError('wrong number of FASTQ files for ' + tech)
    handles = [gzip.open(p, 'rb') if str(p).endswith('.gz') else open(p, 'rb') for p in paths]
    exe = pathlib.Path(__file__).resolve().parent / 'mapper'
    command = [str(exe), ref, out, threads, tech]
    try:
        if int(threads) == 1:
            # Avoid overlapping decompression CPU with the sole mapping worker.
            with tempfile.TemporaryFile(dir=exe.parent) as spool:
                for batch in batches(handles):
                    spool.write(batch)
                spool.seek(0)
                return subprocess.call(command, stdin=spool)
        proc = subprocess.Popen(command, stdin=subprocess.PIPE)
        try:
            for batch in batches(handles):
                proc.stdin.write(batch)
            proc.stdin.close()
            return proc.wait()
        except BrokenPipeError:
            return proc.wait() or 1
        except BaseException:
            proc.terminate()
            proc.wait()
            raise
    finally:
        for handle in handles:
            handle.close()


if __name__ == '__main__':
    sys.exit(main())
