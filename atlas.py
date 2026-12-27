"""Start a synthetic walkthrough or read an existing V3 archive, always on loopback."""
import argparse
import json
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'src'))
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[key] = '1'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--products', type=Path, help='Existing V3 product directory, read-only')
    parser.add_argument('--port', type=int, default=8736, choices=range(1024, 65536), metavar='PORT')
    parser.add_argument('--legacy-demo', action='store_true', help='Run the older two-method example')
    args = parser.parse_args()
    if args.products is None and not args.legacy_demo:
        sys.path.insert(0, str(HERE / 'demo'))
        from viewer import serve
        return serve(args.port)
    with TemporaryDirectory(prefix='dropout-atlas-') as temp:
        demo = args.products is None
        base = Path(temp) if demo else args.products.resolve()
        if demo:
            (base / 'config.json').write_bytes((HERE / 'config.json').read_bytes())
        else:
            required = ['cache/allowlist.json', 'cache/warnings.json', 'cache/roman/library.npz',
                        'cache/roman/measurements.npz', 'config.json']
            required += [f'cache/roman/{name}/inputs.npz' for name in
                         ('real', 'expansion', 'legacy', 'interior', 'virtual', 'virtual_alt', 'validation_k8')]
            for item in required:
                if not (base / item).is_file():
                    parser.error(f'Incomplete V3 products. Missing {item}. Omit --products for the demo.')
            if json.loads((base / 'config.json').read_text()) != json.loads((HERE / 'config.json').read_text()):
                parser.error('Archive configuration differs from the release.')
        cwd = Path.cwd()
        try:
            os.chdir(base)
            if demo:
                from demo import generate
                generate()
            from viewer import serve
            serve(args.port, demo)
        finally:
            os.chdir(cwd)


if __name__ == '__main__':
    main()
