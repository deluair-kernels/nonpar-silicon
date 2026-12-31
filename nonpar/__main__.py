import argparse
import json
import sys
import nonpar

parser = argparse.ArgumentParser(prog="python -m nonpar")
parser.add_argument("method", choices=nonpar.__all__)
parser.add_argument(
    "arguments", nargs="?", help="JSON keyword arguments (default stdin)"
)
args = parser.parse_args()
try:
    data = json.loads(args.arguments) if args.arguments else json.load(sys.stdin)
    print(json.dumps(getattr(nonpar, args.method)(**data), allow_nan=False))
except (ValueError, TypeError, ArithmeticError) as e:
    parser.error(str(e))
