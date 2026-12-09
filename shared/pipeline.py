#!/usr/bin/env python3
"""Read one stage out of a pipeline.yaml.

Each pipeline folder holds a single pipeline.yaml. Its top-level keys are the
stages. This script hands one stage to nextflow as a params file, or prints one
value for a shell script to read.

Keys that start with `_` are notes for the reader, not nextflow parameters.
This script drops them. nf-core pipelines run with `--validate_params true`
and stop on a parameter they do not know.

Usage:
    pipeline.py params <pipeline.yaml> <stage> <output.yaml> [key=value ...]
    pipeline.py get    <pipeline.yaml> <stage>.<key> [fallback]
"""

import sys

import yaml

PLACEHOLDER = "CHANGE_ME"


def load(path):
    with open(path) as handle:
        return yaml.safe_load(handle) or {}


def strip_notes(block):
    """Remove the `_`-prefixed reader notes from one stage."""
    return {k: v for k, v in block.items() if not k.startswith("_")}


def cmd_params(config_path, stage, out_path, overrides=()):
    config = load(config_path)
    if stage not in config:
        sys.exit(f"pipeline.py: {config_path} has no stage '{stage}'")

    block = config[stage]
    if not isinstance(block, dict):
        sys.exit(f"pipeline.py: stage '{stage}' is not a block of parameters")

    params = strip_notes(block)

    # key=value pairs run.sh sets itself, so no flag has to beat the params
    # file on the command line.
    for override in overrides:
        key, sep, value = override.partition("=")
        if not sep:
            sys.exit(f"pipeline.py: override '{override}' is not key=value")
        params[key] = value
    unset = [k for k, v in params.items()
             if v is None or v == "" or str(v).strip() == PLACEHOLDER]
    if unset:
        sys.exit(
            f"pipeline.py: stage '{stage}' still needs a value for: {', '.join(sorted(unset))}\n"
            f"             Edit {config_path} and run again."
        )

    with open(out_path, "w") as handle:
        yaml.safe_dump(params, handle, default_flow_style=False, sort_keys=True)


def cmd_get(config_path, dotted, fallback=None):
    config = load(config_path)
    value = config
    for key in dotted.split("."):
        if not isinstance(value, dict) or key not in value:
            if fallback is not None:
                print(fallback)
                return
            sys.exit(f"pipeline.py: {config_path} has no key '{dotted}'")
        value = value[key]

    if str(value).strip() == PLACEHOLDER:
        sys.exit(f"pipeline.py: '{dotted}' is still {PLACEHOLDER} in {config_path}.\n"
                 f"             Edit it and run again.")

    if isinstance(value, bool):
        print("true" if value else "false")
    elif value is None:
        print(fallback if fallback is not None else "")
    else:
        print(value)


def main():
    args = sys.argv[1:]
    if len(args) >= 4 and args[0] == "params":
        cmd_params(args[1], args[2], args[3], args[4:])
    elif len(args) >= 3 and args[0] == "get":
        cmd_get(args[1], args[2], args[3] if len(args) > 3 else None)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
