"""現行のrank-1 FFTを公開batch CLIで往復検査する。Python 3.8以降，外部依存なし。"""

import argparse
import math
from pathlib import Path
import random
import re
import statistics
import subprocess
import sys
import time


def generate_vector(kind, size, seed):
    rng = random.Random(seed)
    if kind == 'random':
        return [complex(rng.uniform(-1, 1)) for _ in range(size)]
    if kind == 'complex_random':
        return [complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(size)]
    if kind == 'sin':
        return [complex(math.sin(6 * math.pi * i / size)) for i in range(size)]
    return [complex(i == size // 2) for i in range(size)]


def exact_literal(value):
    # The generated corpus has ten decimal places; encode those values as exact rationals.
    # N later supplies the input information explicitly instead of relying on decimal literal precision.
    def part(number):
        return '{}/10000000000'.format(int(round(number * 10000000000)))
    if value.imag == 0:
        return part(value.real)
    return '{}+({})*I'.format(part(value.real), part(value.imag))


def parse_vector(text, size):
    text = text.strip()
    if not (text.startswith('{') and text.endswith('}')) or '{' in text[1:-1] or '}' in text[1:-1]:
        raise ValueError('Expected one evaluated rank-1 array')
    values = [complex(re.sub(r'\s+', '', token).replace('I', 'j')) for token in text[1:-1].split(',')]
    if len(values) != size or any(not (math.isfinite(v.real) and math.isfinite(v.imag)) for v in values):
        raise ValueError('FFT output has the wrong length or a nonfinite element')
    return values


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', required=True, help='path to the mmCal executable')
    parser.add_argument('--size', type=int, default=512, help='vector length')
    parser.add_argument('--kind', choices=['random', 'sin', 'impulse', 'complex_random'], default='random')
    parser.add_argument('--seed', type=int, default=1234)
    parser.add_argument('--max-abs', type=float, default=1e-11)
    parser.add_argument('--mean-abs', type=float, default=1e-13)
    parser.add_argument('--max-rel', type=float, default=1e-7)
    parser.add_argument('--energy-rel', type=float, default=1e-15)
    parser.add_argument('--repeat', type=int, default=1)
    parser.add_argument('--timeout', type=float, default=3600)
    parser.add_argument('--keep-files', action='store_true')
    args = parser.parse_args(argv)
    if args.size < 1 or args.repeat < 1 or args.timeout <= 0 or not math.isfinite(args.timeout):
        parser.error('size, repeat and timeout must be positive and finite')
    if any(not math.isfinite(v) or v < 0 for v in (args.max_abs, args.mean_abs, args.max_rel, args.energy_rel)):
        parser.error('error thresholds must be nonnegative and finite')
    exe = Path(args.exe).expanduser().resolve()
    if not exe.is_file():
        parser.error('executable not found: {}'.format(exe))
    generated = generate_vector(args.kind, args.size, args.seed)
    expected = [complex(round(v.real, 10), round(v.imag, 10)) for v in generated]
    source = '{' + ','.join(exact_literal(v) for v in expected) + '}'
    script = 'N[ifft[fft[N[' + source + ',30]]],16]\n'
    elapsed = []
    try:
        for run in range(args.repeat):
            started = time.perf_counter()
            process = subprocess.run([str(exe), '--batch'], input=script, stdout=subprocess.PIPE,
                                     stderr=subprocess.PIPE, encoding='utf-8', errors='replace', timeout=args.timeout)
            elapsed.append(time.perf_counter() - started)
            if process.returncode:
                print(process.stderr.strip(), file=sys.stderr)
                return 2
            actual = parse_vector(process.stdout, args.size)
            errors = [abs(a - b) for a, b in zip(actual, expected)]
            relative = [error / max(abs(value), 1e-15) for error, value in zip(errors, expected)]
            energy_a = sum(abs(v) ** 2 for v in actual)
            energy_e = sum(abs(v) ** 2 for v in expected)
            energy_error = abs(energy_a - energy_e) / max(energy_e, 1e-15)
            passed = max(errors) <= args.max_abs and statistics.mean(errors) <= args.mean_abs \
                and max(relative) <= args.max_rel and energy_error <= args.energy_rel
            print('[{}] FFT round trip: {} length={} run={}/{} max_abs={:.3e} mean_abs={:.3e} '
                  'max_rel={:.3e} energy_rel={:.3e} seconds={:.6f}'.format(
                      'PASS' if passed else 'FAIL', args.kind, args.size, run + 1, args.repeat,
                      max(errors), statistics.mean(errors), max(relative), energy_error, elapsed[-1]))
            if args.keep_files:
                destination = Path('test_results/fft_{}_{}'.format(args.kind, args.size))
                destination.mkdir(parents=True, exist_ok=True)
                (destination / 'input.txt').write_text(source + '\n', encoding='utf-8')
                (destination / 'output.txt').write_text(process.stdout, encoding='utf-8')
            if not passed:
                return 1
    except (ValueError, subprocess.TimeoutExpired) as error:
        print('FFT runner error: {}'.format(error), file=sys.stderr)
        return 2
    print('median seconds: {:.6f}'.format(statistics.median(elapsed)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
