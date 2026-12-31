import argparse
import csv
import json
import sys

import nonpar

parser = argparse.ArgumentParser(prog="python -m nonpar")
parser.add_argument("method", choices=nonpar.__all__)
parser.add_argument("arguments", nargs="?", help="JSON keyword arguments")
parser.add_argument(
    "--file",
    help="CSV, JSON records, or JSON keyword object, optionally gzip compressed for records",
)
parser.add_argument("--columns", nargs="+")
parser.add_argument("--by", help="group column in first appearance order")
parser.add_argument("--missing", choices=("omit", "raise"), default="omit")
args = parser.parse_args()
try:
    if args.columns:
        if not args.file:
            parser.error("--columns requires --file")
        answer = nonpar.analyze_file(
            args.method,
            args.file,
            args.columns,
            by=args.by,
            missing=args.missing,
            **json.loads(args.arguments or "{}"),
        )
    else:
        if args.by or args.file and args.arguments:
            parser.error("use --columns with file options")
        if args.file:
            with open(args.file, encoding="utf-8-sig") as stream:
                data = json.load(stream)
        else:
            data = (
                json.loads(args.arguments) if args.arguments else json.load(sys.stdin)
            )
        answer = getattr(nonpar, args.method)(**data)
    print(json.dumps(answer, allow_nan=False))
except (ValueError, TypeError, ArithmeticError, OSError, csv.Error) as e:
    parser.error(str(e))
