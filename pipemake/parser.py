import os
import re
import sys
import math
import random
import string
import logging
import argparse
import datetime

from pydoc import locate
from collections import defaultdict


def jobRandomString(num_chars=4):
    global random_string

    # Create a random string, if not done already
    if not random_string:
        random_string = "".join(
            random.choices(string.digits + string.ascii_uppercase, k=num_chars)
        )

    return random_string


def jobTimeStamp():
    global time_stamp

    # Create a time stamp, if not done already
    if not time_stamp:
        time_stamp = datetime.datetime.now().strftime("%Y-%m-%d")

    return time_stamp


def confirmDir():
    """Custom action to confirm directory exists"""

    class customAction(argparse.Action):
        def __call__(self, parser, args, value, option_string=None):
            if not os.path.isdir(value):
                parser.error(f"Unable to find directory: {value}")
            setattr(args, self.dest, value)

    return customAction


def confirmFile():
    """Custom action to confirm file exists"""

    class customAction(argparse.Action):
        def __call__(self, parser, args, value, option_string=None):
            if not os.path.isfile(value):
                parser.error(f"Unable to find file: {value}")
            setattr(args, self.dest, value)

    return customAction


def externalPath():
    class customAction(argparse.Action):
        def __call__(self, parser, args, value, option_string=None):
            if not os.path.exists(value):
                parent_dir = os.path.dirname(value)
                if not os.path.isdir(parent_dir):
                    parser.error(
                        f"Unable to find directory or parent directory for external path: {value}"
                    )
            setattr(args, self.dest, os.path.abspath(value))

    return customAction


def ValueRange(num_type, min_value=None, max_value=None):
    # Check if the num_type is valid
    if num_type not in (int, float):
        raise TypeError("num_type must be int or float")

    # Confirm at least one bound is provided
    if min_value is None and max_value is None:
        raise ValueError("At least one of min_value or max_value must be provided")

    # Unbounded sides use infinity, which also rejects NaN values
    lo = float("-inf") if min_value is None else min_value
    hi = float("inf") if max_value is None else max_value

    def checker(value):
        try:
            x = num_type(value)
        except ValueError:
            raise argparse.ArgumentTypeError(
                f"{value!r} is not a valid {num_type.__name__}"
            )

        if not (lo <= x <= hi):
            if min_value is None:
                raise argparse.ArgumentTypeError(
                    f"{x} is above the maximum ({max_value})"
                )
            if max_value is None:
                raise argparse.ArgumentTypeError(
                    f"{x} is below the minimum ({min_value})"
                )
            raise argparse.ArgumentTypeError(
                f"{x} not in range [{min_value}, {max_value}]"
            )
        return x

    return checker


def PositiveFloat(value):
    # Check if the value can be converted to a float
    try:
        x = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{value!r} is not a valid float")

    # NaN and infinity are rejected along with zero and negative values
    if not math.isfinite(x) or x <= 0:
        raise argparse.ArgumentTypeError(f"{value!r} must be a number greater than 0")
    return x


class MyParser(argparse.ArgumentParser):
    def error(self, message):
        # Print the help text first, so the error is the last thing displayed
        self.print_help(sys.stderr)
        sys.stderr.write("\nerror: %s\n" % message)
        sys.exit(2)


class SubcommandHelpFormatter(argparse.RawDescriptionHelpFormatter):
    def _format_action(self, action):
        parts = super(argparse.RawDescriptionHelpFormatter, self)._format_action(action)
        if action.nargs == argparse.PARSER:
            parts = "\n".join(parts.split("\n")[1:])
        return parts


class PipelineParser:
    def __init__(self, config_pipelines):
        # Create the pipeline selection parser
        # Assign the config loading warnings, displayed after the help text
        epilog = "\n".join(
            f"WARNING: {warning}"
            for warning in getattr(config_pipelines, "load_warnings", [])
        )

        self._pipeline_parser = MyParser(
            formatter_class=SubcommandHelpFormatter, epilog=epilog
        )
        self._pipeline_parser._positionals.title = (
            "Pipeline selection argument options (positional)"
        )

        # Create the pipeline subparsers
        self._pipeline_subparsers = self._pipeline_parser.add_subparsers(
            dest="pipeline", required=True
        )

        # Ceate a dictionary to store each subparser
        self._pipeline_subparsers_dict = {}

        # Create a dictionary to store the pipeline unparsed arguments
        self._pipeline_arguments_dict = defaultdict(lambda: defaultdict(str))

        # Load the pipeline in sorted order
        for pipeline_name in sorted(config_pipelines.keys()):
            # Assign the arguments for each pipeline
            self._assignPipeline(pipeline_name, config_pipelines[pipeline_name])

    def _assignPipeline(self, pipeline_name, pipeline_config):
        # Assign the pipeline parser
        pipeline_parser_dict = pipeline_config.parser_dict

        # Create the subparser
        self._pipeline_subparsers_dict[pipeline_name] = (
            self._pipeline_subparsers.add_parser(
                pipeline_name,
                help=pipeline_parser_dict["help"] + f" (v{pipeline_config.version})",
                add_help=False,
                epilog=self._pipeline_parser.epilog,
            )
        )

        # Create the argument groups for the pipeline
        pipeline_arg_groups = {}

        # Add the required argument group
        pipeline_arg_groups["required"] = self._pipeline_subparsers_dict[
            pipeline_name
        ].add_argument_group(f"{pipeline_name} required arguments")

        # Loop the pipeline groups
        for pipeline_arg_group in pipeline_parser_dict["arg-groups"]:
            # Create the argument group, if not the basic subparsers
            if pipeline_arg_group == "basic":
                continue

            # Check if the group already exists, then raise an exception if it does
            if pipeline_arg_group in pipeline_arg_groups:
                raise Exception(
                    f"Cannot create group {pipeline_arg_group}. Group already exists."
                )

            # Create the argument group
            pipeline_arg_groups[pipeline_arg_group] = self._pipeline_subparsers_dict[
                pipeline_name
            ].add_argument_group(f"{pipeline_name} {pipeline_arg_group} arguments")

        # Add the optional argument group
        pipeline_arg_groups["optional"] = self._pipeline_subparsers_dict[
            pipeline_name
        ].add_argument_group(f"{pipeline_name} optional arguments")

        # Loop the pipeline argument groups
        for pipeline_arg_group, group_args in pipeline_parser_dict[
            "arg-groups"
        ].items():
            # Check if mutually exclusive arguments are present
            for mutually_exclusive_name, mutually_exclusive_args in self._yeildGroup(
                "mutually-exclusive-args", group_args
            ):
                # Confirm the mutually exclusive group has not been created
                if mutually_exclusive_name in pipeline_arg_groups:
                    raise Exception(
                        f"Cannot create mutually exclusive group {mutually_exclusive_name}. Group already exists."
                    )

                # Check if the group is required, if not given
                if "required" not in mutually_exclusive_args:
                    mutually_exclusive_args["required"] = False

                # Reassign the pipeline_arg_group based on required status
                if (
                    pipeline_arg_group == "basic"
                    and mutually_exclusive_args["required"]
                ):
                    mutually_exclusive_group = "required"
                elif pipeline_arg_group == "basic":
                    mutually_exclusive_group = "optional"
                else:
                    mutually_exclusive_group = pipeline_arg_group

                # Create the mutually exclusive group
                pipeline_arg_groups[mutually_exclusive_name] = pipeline_arg_groups[
                    mutually_exclusive_group
                ].add_mutually_exclusive_group(
                    required=mutually_exclusive_args["required"]
                )

            # Create dict to store the arg wildcard
            arg_wildcards = {}

            # Check if wildcards are present
            for wildcard_name, wildcards_value in self._yeildGroup(
                "wildcards-args", group_args
            ):
                # Assign argument wildcards, if not a formatted string
                if "{" not in wildcards_value and "}" not in wildcards_value:
                    arg_wildcards[wildcard_name] = [wildcards_value]

                # Assign the argument wildcards, if a formatted string
                else:
                    arg_wildcards[wildcard_name] = re.findall(
                        r"\{(.*?)\}", wildcards_value
                    )

                # Add the argument to the args argument group
                self._pipeline_arguments_dict[pipeline_name][
                    wildcard_name.replace("-", "_")
                ] = wildcards_value

            # Check if wildcards are present
            for pipeline_arg_name, arg_args in self._yeildGroup("args", group_args):
                # Create a copy of the arg_args to avoid modifying the original
                _arg_args = arg_args.copy()

                # Process and arg type, if applicable
                if "type" in _arg_args:
                    _arg_args = self._processArgType(_arg_args)

                # Warn if an externalPath argument sets options that are overridden
                if "action" in _arg_args and _arg_args["action"] == "externalPath":
                    if "default" in _arg_args or (
                        "required" in _arg_args and not _arg_args["required"]
                    ):
                        logging.warning(
                            "externalPath overrides default and required options. Please update the config to remove this warning."
                        )

                # Process the arg action, if applicable
                if "action" in _arg_args:
                    _arg_args = self._processArgAction(_arg_args)

                # Process the arg default, if applicable
                if "default" in _arg_args:
                    _arg_args = self._processArgDefaults(_arg_args)

                # Assign the argument wildcards, if applicable
                if "wildcards" in _arg_args:
                    _arg_args = self._processArgWildcard(
                        pipeline_arg_name, _arg_args, arg_wildcards
                    )

                # Check if a default value exists
                elif "default" in _arg_args and not isinstance(
                    _arg_args["default"], dict
                ):
                    # Add the default string to the help message
                    _arg_args["help"] += f' (default: { _arg_args["default"]})'

                # Process the arg range, if applicable
                if "range" in _arg_args:
                    _arg_args["type"] = self._processArgRange(_arg_args)["type"]

                # Reassign the pipeline_arg_group based on required status
                if "mutually-exclusive" in _arg_args:
                    arg_group = _arg_args["mutually-exclusive"]
                    del _arg_args["mutually-exclusive"]
                elif (
                    pipeline_arg_group == "basic"
                    and "required" in _arg_args
                    and _arg_args["required"]
                ):
                    arg_group = "required"
                elif pipeline_arg_group == "basic":
                    arg_group = "optional"
                else:
                    arg_group = pipeline_arg_group

                # Skip setup arguments for now, they will be check by the pipelineIO module
                if "setup-arg" in _arg_args:
                    del _arg_args["setup-arg"]

                # Assign the argument
                pipeline_arg_groups[arg_group].add_argument(
                    f"--{pipeline_arg_name}", **_arg_args
                )

        # Add the common optional arguments, but at the end of the list
        pipeline_arg_groups["optional"].add_argument(
            "--workflow-dir",
            help="Assign the workflow directory. If not provided a default will be used.",
            type=str,
            default=f"Workflow_{jobTimeStamp()}_{jobRandomString()}",
        )
        pipeline_arg_groups["optional"].add_argument(
            "--scale-threads",
            help="Scale the threads for each task (must be greater than 0)",
            type=PositiveFloat,
            default=1.0,
        )
        pipeline_arg_groups["optional"].add_argument(
            "--scale-mem",
            help="Scale the memory (RAM) for each task (must be greater than 0)",
            type=PositiveFloat,
            default=1.0,
        )
        pipeline_arg_groups["optional"].add_argument(
            "--resource-yml",
            help="Create a seperate resource yaml",
            action="store_true",
        )
        pipeline_arg_groups["optional"].add_argument(
            "--singularity-dir",
            help="Assign different directory of singularity images",
            type=str,
        )
        pipeline_arg_groups["optional"].add_argument(
            "--overwrite",
            help="If the workflow directory already exists, permanently delete it and everything in it before creating the workflow (by default pipemake stops if the directory exists)",
            action="store_true",
            dest="overwrite",
        )
        pipeline_arg_groups["optional"].add_argument(
            "-h", "--help", action="help", help="show this help message and exit"
        )

    def returnArgs(self):
        parser_dict = vars(self._pipeline_parser.parse_args())
        parser_dict.update(self._pipeline_arguments_dict[parser_dict["pipeline"]])
        return parser_dict

    @classmethod
    def create(cls, config_pipelines):
        return cls(config_pipelines)

    @staticmethod
    def _yeildGroup(group_name, group_args):
        if group_name in group_args:
            for group_name, group_dict in group_args[group_name].items():
                yield group_name, group_dict

    @staticmethod
    def _processArgType(arg_args):
        try:
            arg_type = locate(arg_args["type"])
        except:
            logging.exception(f"Unable to locate type: {arg_args['type']}")
            raise

        # locate returns None for an unknown name, so confirm the type is callable
        if not callable(arg_type):
            raise ValueError(f"Unable to locate type: {arg_args['type']}")

        # Check if the type is bool, which is not supported
        if arg_type is bool:
            raise ValueError(
                "Type bool is not supported, use action: store_true or store_false"
            )

        arg_args["type"] = arg_type
        return arg_args

    @staticmethod
    def _processArgAction(arg_args):
        # Assign the confirmDir action
        if arg_args["action"] == "confirmDir":
            arg_args["action"] = confirmDir()

        # Assign the confirmFile action
        elif arg_args["action"] == "confirmFile":
            arg_args["action"] = confirmFile()

        # Assign the externalPath action
        elif arg_args["action"] == "externalPath":
            arg_args["action"] = externalPath()
            arg_args["required"] = True

        return arg_args

    @staticmethod
    def _processArgRange(arg_args):
        # Skip if the range is not a dictionary
        if not isinstance(arg_args["range"], dict):
            return arg_args

        range_dict = arg_args["range"]

        # Check for unsupported range keys
        unsupported_keys = set(range_dict) - {"min", "max"}
        if unsupported_keys:
            raise Exception(
                f"Range only supports min and max values, found: {sorted(unsupported_keys)}"
            )

        # Assign the min and max values, either may be omitted
        min_value = range_dict.get("min")
        max_value = range_dict.get("max")
        value_type = arg_args["type"]

        # Check that at least one value is present
        if min_value is None and max_value is None:
            raise Exception(f"Range must contain a min and/or max value: {range_dict}")

        # Check if the min and max values are valid
        for bound in (min_value, max_value):
            if bound is not None and (
                isinstance(bound, bool) or not isinstance(bound, (int, float))
            ):
                raise Exception(
                    f"Range min and max values must be int or float: {range_dict}"
                )

        # Check that min is not greater than max
        if min_value is not None and max_value is not None and min_value > max_value:
            raise Exception(f"Range min is greater than max: {range_dict}")

        arg_args["type"] = ValueRange(value_type, min_value, max_value)
        del arg_args["range"]

        # Add the range to the help message
        if min_value is not None and max_value is not None:
            range_str = f"{min_value} to {max_value}"
        elif min_value is not None:
            range_str = f"at least {min_value}"
        else:
            range_str = f"at most {max_value}"
        arg_args["help"] += f" (supported range: {range_str})"
        return arg_args

    @staticmethod
    def _processArgDefaults(arg_args):
        # Skip if the default is not a dictionary
        if not isinstance(arg_args["default"], dict):
            return arg_args

        # Assign the default string
        default_str = arg_args["default"]["str"]

        # Process suffix strings
        if "suffix" in arg_args["default"]:
            # Check if the suffix is a string, then convert to a list
            if isinstance(arg_args["default"]["suffix"], str):
                arg_args["default"]["suffix"] = [arg_args["default"]["suffix"]]

            # Loop the suffixes
            for suffix in arg_args["default"]["suffix"]:
                # Add underscores if needed
                if default_str:
                    default_str += "_"

                # Process suffix strings
                if isinstance(suffix, str):
                    default_str += suffix

                # Process suffix dicts
                elif isinstance(suffix, dict):
                    # Convert the suffix dict to lowercase keys
                    suffix_dict = {_k.lower(): _v for _k, _v in suffix.items()}

                    if "function" not in suffix_dict:
                        raise Exception(f"Suffix dict not supported: {suffix_dict}")

                    if suffix_dict["function"] == "jobTimeStamp":
                        default_str += jobTimeStamp()
                    elif suffix_dict["function"] == "jobRandomString":
                        default_str += jobRandomString()
                    else:
                        raise Exception(
                            f"Function not supported: {suffix_dict['function']}"
                        )

        # Assign the default string
        arg_args["default"] = default_str

        return arg_args

    @staticmethod
    def _processArgWildcard(pipeline_arg_name, arg_args, arg_wildcards):
        # Check if the wildcards is valid
        if arg_args["wildcards"] not in arg_wildcards:
            raise Exception(
                f'Wildcards not found ({arg_args["wildcards"]}) for argument {pipeline_arg_name}'
            )

        # Confirm no default value is present
        if "default" in arg_args:
            raise Exception(
                f'Wildcards are incompatible with default values ({arg_args["default"]}) for argument {pipeline_arg_name}'
            )

        # Add the default string to the help message
        arg_args["help"] += (
            f' (supported wildcards: {", ".join(arg_wildcards[arg_args["wildcards"]])})'
        )

        del arg_args["wildcards"]

        return arg_args


# Create variables to store randomString and timeStamp
random_string = None
time_stamp = None
