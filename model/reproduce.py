"""Offline reconstruction of the numerical archive and optionally the figures."""
import argparse
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--figures', action='store_true',
                        help='also rerender figures (requires matplotlib)')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    out = root / 'results'
    out.mkdir(exist_ok=True)
    # implementation imports analyse, which generates the standardized outputs first.
    commands = ['benchmark', 'implementation', 'persistence', 'decision_checks',
                'budget_inputs', 'check_results', 'extension', 'verify_thresholds',
                'visit_timing', 'verify_policy']
    if args.figures:
        commands.append('figures')
    for name in commands:
        print(f'Running {name}.py', flush=True)
        command = [sys.executable, '-B', '-X', 'utf8', str(root / (name + '.py'))]
        if name == 'benchmark':
            capture = subprocess.run(command, check=True, stdout=subprocess.PIPE)
            (out / 'liang_reconstruction.txt').write_bytes(capture.stdout)
        else:
            subprocess.run(command, check=True)
    print('All numerical checks passed.')


if __name__ == '__main__':
    main()
