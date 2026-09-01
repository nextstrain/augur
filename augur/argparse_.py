"""
Custom helpers for the argparse standard library.
"""
import argparse
import configargparse
import os
from argparse import Action, ArgumentDefaultsHelpFormatter, _ArgumentGroup, _SubParsersAction
from collections import OrderedDict
from itertools import chain
from pathlib import Path
from textwrap import dedent, indent as indent_text
from typing import Iterable, Optional, Tuple, Union
from .config import custom_yaml_loader, get_search_paths, resolve_path
from .errors import AugurError
from .io.print import indented_list, _n
from .rst import rst_to_text
from .schema import load_augur_json_schema
from .types import ValidationMode


CONFIG_FILE_ARG = "--config"


class CustomArgumentParser(configargparse.ArgumentParser):
    """
    Custom argument parser for ConfigArgParse.
    """
    def __init__(self, *args, **kwargs):
        kwargs.setdefault("config_file_parser_class", CustomYAMLConfigFileParser)
        super().__init__(*args, **kwargs)
        self.config_file_action = None

    def add_argument(self, *args, cli_only: bool = False, **kwargs):
        action = super().add_argument(*args, **kwargs)

        # Inject the custom `cli_only` parameter as an attribute on the action
        # for downstream use.
        setattr(action, "cli_only", cli_only)

        # Default allows multiple config file arguments, but we want only one
        # and with a specific name.
        if kwargs.get("is_config_file_arg"):
            if self.config_file_action is not None:
                raise ValueError("More than one argument with is_config_file_arg=True is not supported.")
            assert action.option_strings == [CONFIG_FILE_ARG]

            # Save it for easy access by other methods.
            self.config_file_action = action

        return action

    def add_argument_group(self, *args, **kwargs):
        # Use custom class to support the custom `cli_only` parameter on
        # arguments added to groups.
        group = CustomArgumentGroup(self, *args, **kwargs)
        self._action_groups.append(group)
        return group

    def add_mutually_exclusive_group(self, **kwargs):
        # Use custom class to support the custom `cli_only` parameter on
        # arguments added to mutually exclusive groups.
        group = CustomMutuallyExclusiveGroup(self, **kwargs)
        self._mutually_exclusive_groups.append(group)
        return group

    def get_possible_config_keys(self, action):
        """
        This method decides which actions can be set in a config file and what
        their keys will be. It returns a list of 0 or more keys which can be
        used in a config YAML file.
        """
        keys = super().get_possible_config_keys(action)

        # Default uses dashes for config key names (`foo-bar`), but we want
        # underscores (`foo_bar`).
        keys = [k.replace('-', '_') for k in keys]

        # Only expose one key per option.
        return keys[:1]

    def convert_item_to_command_line_arg(self, action, key, value):
        """
        This method converts a config file entry into CLI arguments.

        It is called in ConfigArgParse's parse_known_args().
        """
        # Default converts invalid options into CLI arguments, which causes
        # argparse to fail with misleading CLI syntax errors. Instead, omit them
        # so our custom validation in parse_known_args() can show the error with
        # config file syntax.
        if action is None:
            return []

        # Default ignores False values for action="store_true". This behavior
        # makes sense on the CLI which has no distinction between False and None
        # (unset), but not in a config file.
        #
        # Allow explicit False values by finding and returning an option string
        # for the action="store_false" pair. Note that this only works when
        # there is a matching action="store_false" pair.
        if isinstance(action, argparse._StoreTrueAction):
            if value.lower() == "false":
                for a in self._actions:
                    if a.dest == action.dest and isinstance(a, argparse._StoreFalseAction):
                        return [a.option_strings[0]]

        # Default only converts lists for actions that subclass
        # argparse._StoreAction or argparse._AppendAction, which excludes our
        # custom ExtendOverwriteDefault. Handle those here so that any option
        # taking a variable number of arguments can be set to a list.
        if isinstance(value, list):
            # Simplified condition from super().convert_item_to_command_line_arg()
            accepts_list_and_has_nargs = (
                action.nargs in ("+", "*")
                or (isinstance(action.nargs, int) and action.nargs > 1)
            )
            if accepts_list_and_has_nargs:
                command_line_key = action.option_strings[-1]
                return [command_line_key, *map(str, value)]

        return super().convert_item_to_command_line_arg(action, key, value)

    def parse_known_args(self, args, namespace=None, **kwargs):
        """
        This method is defined by:

        1. argparse, to parse command line options into an argparse Namespace.
        2. ConfigArgParse, to inject values from the config file into the args
           namespace.
        3. Augur (us), to validate the config file. We do this before calling
           ConfigArgParse's parse_known_args() to prevent synthesized CLI args
           from being shown in argparse errors.
        4. Augur (us), to resolve relative paths specified in the config
           file.
        """
        # Exit early when --config is not used.
        if (
            self.config_file_action is None
            or not (config_file := self._get_config_file_path(args))
        ):
            return super().parse_known_args(args=args, namespace=namespace, **kwargs)

        # Collect config keys.
        try:
            with open(config_file) as f:
                config_keys = set(self._config_file_parser.parse(f).keys())
                config_keys.discard("$schema")
        except configargparse.ConfigFileParserException as err:
            self.error_only(f"{err}\n")

        # Default shows CLI errors for invalid entries in the file, which is
        # misleading. Instead, validate keys and values against the command's
        # config schema.
        self._validate_config_schema(config_file)

        # Default allows command line arguments to override config file values
        # that share the same dest, but we want them to be mutually exclusive.
        conflicts = []

        # Also, default reports mixed YAML/CLI conflicts within a mutually
        # exclusive group using CLI option syntax which the user never typed.
        # Detect those here and report them with YAML syntax.
        #
        # NOTE: This is stricter than argparse for false flags. For example in
        # augur refine, keep_polytomies: false in config YAML is omitted by
        # ConfigArgParse so argparse would allow --stochastic-resolve on the
        # CLI, but it's reported as a conflict here.
        exclusive_conflicts = []

        # Options on the command line, as (action, option string) pairs.
        cli_options = [
            (action, opt)
            for action in self._actions
            for opt in action.option_strings
            if configargparse.already_on_command_line(args, [opt], self.prefix_chars)
        ]

        for key in config_keys:
            # Find the action associated with this config key.
            config_action = next(action for action in self._actions if key in self.get_possible_config_keys(action))
            exclusive_actions = {
                action
                for group in self._mutually_exclusive_groups
                if config_action in group._group_actions
                for action in group._group_actions
            }

            # Check for conflicts with options on the command line.
            for action, opt in cli_options:
                if action.dest == config_action.dest:
                    conflicts.append((key, opt))
                elif action in exclusive_actions:
                    exclusive_conflicts.append((key, opt))

        if conflicts:
            conflict_strings = [
                f"{key} (config YAML), {cli_opt} (CLI)"
                for key, cli_opt in sorted(conflicts)
            ]
            self.error_only(dedent(f"""\
                Options can be specified in either {CONFIG_FILE_ARG} or on the CLI, but not both.

                The following {_n("option was", "options were", len(conflicts))} specified in both:

                  {indented_list(conflict_strings, '                ' + '  ')}
                """))

        if exclusive_conflicts:
            exclusive_conflict_strings = [
                f"{key} (config YAML), {cli_opt} (CLI)"
                for key, cli_opt in sorted(exclusive_conflicts)
            ]
            self.error_only(dedent(f"""\
                The following config YAML and CLI options are mutually exclusive:

                  {indented_list(exclusive_conflict_strings, '                ' + '  ')}
                """))

        # NOTE: `namespace` needs to be separated from `kwargs` because it's
        # sometimes used positionally in argparse.
        parsed_args, unknown_args = super().parse_known_args(args=args, namespace=namespace, **kwargs)

        # Default leaves relative paths as-is, meaning open_file() etc. will
        # resolve paths relative to the current working directory.
        # This makes sense for values set in the CLI, but values set in config
        # YAML should be resolved according to AUGUR_SEARCH_PATHS.
        search_paths = get_search_paths(config_file)
        for action in self._actions:
            if action.type not in (InputFile, InputDir):
                continue
            if any(k in config_keys for k in self.get_possible_config_keys(action)):
                old_value = getattr(parsed_args, action.dest, None)
                try:
                    if isinstance(old_value, list):
                        new_value = [
                            str(resolve_path(Path(item), search_paths))
                            for item in old_value
                        ]
                    else:
                        new_value = str(resolve_path(Path(old_value), search_paths))
                except AugurError as err:
                    # Parsing happens outside of the usual AugurError
                    # handling, so show the error here.
                    self.error_only(f"{err}\n")

                setattr(parsed_args, action.dest, new_value)

        return parsed_args, unknown_args

    def _validate_config_schema(self, config_file):
        """
        Validate the config file against the JSON schema for this command.
        """
        # Imported here to avoid a circular import
        from .validate import validate_json, ValidateError

        # e.g. "augur refine" → "schema-refine-config.json"
        command_name = "-".join(self.prog.split()[1:])
        schema = load_augur_json_schema(f"schema-{command_name}-config.json")

        with open(config_file) as f:
            config = custom_yaml_loader().load(f)

        try:
            validate_json(config, schema, config_file)
        except ValidateError as err:
            self.error_only(f"{err}\n")

    def _get_config_file_path(self, args):
        """
        Extract the path to the config file from CLI arguments.

        This duplicates work done by super().parse_known_args(), but doing it
        separately allows us to add early custom validation of the config file.
        """
        if self.config_file_action is None:
            return None

        for i, arg in enumerate(args):
            if arg == CONFIG_FILE_ARG and i + 1 < len(args):
                return args[i + 1]
            elif arg.startswith(f"{CONFIG_FILE_ARG}="):
                return arg.split("=", 1)[1]

        return None

    def format_help(self):
        # Default adds a final paragraph about CLI values overriding YAML
        # values, but that doesn't apply for us.
        return argparse.ArgumentParser.format_help(self)

    def error_only(self, message):
        """
        An alternative to self.error, without the usage message.
        """
        self.exit(2, f'ERROR: {message}')


class CustomYAMLConfigFileParser(configargparse.YAMLConfigFileParser):
    """
    Custom YAML config file parser for ConfigArgParse.
    """
    def parse(self, stream):
        """
        Parses the keys and values from a config file.

        >>> import io
        >>> parser = CustomYAMLConfigFileParser()
        >>> def parse(text):
        ...     return dict(parser.parse(io.StringIO(text)))

        Scalars are converted to strings.

        >>> parse("{a: text, b: 3, c: 0.5, d: true, e: 2020-01-01}")
        {'a': 'text', 'b': '3', 'c': '0.5', 'd': 'True', 'e': '2020-01-01'}

        Lists of scalars are kept as lists.

        >>> parse("{a: [x, 2, 2020-01-01]}")
        {'a': ['x', 2, '2020-01-01']}

        Error on duplicate keys.

        >>> parse("{a: 1, a: 2}") # doctest: +ELLIPSIS
        Traceback (most recent call last):
          ...
        configargparse.ConfigFileParserException: Couldn't parse config file: while constructing a mapping
        ...
        found duplicate key "a" with value "2" (original value: "1")
        ...

        Error when the top level is not key/value pairs.

        >>> parse("[a, b]") # doctest: +ELLIPSIS
        Traceback (most recent call last):
          ...
        configargparse.ConfigFileParserException: The config file doesn't appear to contain 'key: value' pairs (aka. a YAML mapping). ...
        """
        # Default parser uses PyYAML which has a longstanding bug¹ of silently
        # dropping duplicate keys in a file (not good). Our custom YAML loader
        # uses ruamel.yaml and correctly errors instead.
        # ¹ <https://github.com/yaml/pyyaml/issues/165>
        yaml = custom_yaml_loader()

        try:
            parsed_obj = yaml.load(stream)

        # The error handling and mapping check below are copied from
        # configargparse.YAMLConfigFileParser.parse().
        except Exception as e:
            raise configargparse.ConfigFileParserException("Couldn't parse config file: %s" % e)

        if not isinstance(parsed_obj, dict):
            raise configargparse.ConfigFileParserException(
                "The config file doesn't appear to "
                "contain 'key: value' pairs (aka. a YAML mapping). "
                "yaml.load('%s') returned type '%s' instead of 'dict'."
                % (getattr(stream, "name", "stream"), type(parsed_obj).__name__)
            )

        # Values are validated against the command's JSON schema in
        # CustomArgumentParser.parse_known_args() before they are used, so
        # just convert them for ConfigArgParse here.
        result = OrderedDict()
        for key, value in parsed_obj.items():
            result[key] = value if isinstance(value, list) else str(value)

        return result



def config_key_to_cli_option(key: str) -> str:
    return f"--{key.replace('_', '-')}"


class CustomMutuallyExclusiveGroup(argparse._MutuallyExclusiveGroup):
    """
    Custom class to support the `cli_only` parameter on added arguments.
    """
    def add_argument(self, *args, cli_only: bool = False, **kwargs):
        action = super().add_argument(*args, **kwargs)

        # Inject the custom `cli_only` parameter as an attribute on the action
        # for downstream use.
        setattr(action, "cli_only", cli_only)

        return action


class CustomArgumentGroup(argparse._ArgumentGroup):
    """
    Custom class to support the `cli_only` parameter on added arguments.
    """
    def add_argument(self, *args, cli_only: bool = False, **kwargs):
        action = super().add_argument(*args, **kwargs)

        # Inject the custom `cli_only` parameter as an attribute on the action
        # for downstream use.
        setattr(action, "cli_only", cli_only)

        return action

    def add_mutually_exclusive_group(self, **kwargs):
        group = CustomMutuallyExclusiveGroup(self, **kwargs)
        self._mutually_exclusive_groups.append(group)
        return group


# Include this in an argument help string to suppress the automatic appending
# of the default value by argparse.ArgumentDefaultsHelpFormatter.  This works
# because the automatic appending is conditional on the presence of %(default),
# so we include it but then format it as a zero-length string .0s.  🙃
#
# Another solution would be to add an extra attribute to the argument (the
# argparse.Action instance) and then subclass ArgumentDefaultsHelpFormatter to
# condition on that new attribute, but that seems more brittle.
#
# Copied from the Nextstrain CLI repo
# https://github.com/nextstrain/cli/blob/017c53805e8317951327d24c04184615cc400b09/nextstrain/cli/argparse.py#L13-L21
SKIP_AUTO_DEFAULT_IN_HELP = "%(default).0s"


class HelpFormatter(ArgumentDefaultsHelpFormatter):
    def __init__(self, prog, indent_increment = 2, max_help_position = 24, width = None):
        # Ignore terminal size, unlike standard argparse, as the readability of
        # paragraphs of text suffers at wide widths.  Instead, default to 78
        # columns (80 wide - 2 column gutter), but let that be overridden by an
        # explicit COLUMNS variable or reduced by a smaller actual terminal.
        if width is None:
            try:
                width = int(os.environ["COLUMNS"])
            except (KeyError, ValueError):
                try:
                    width = min(os.get_terminal_size().columns, 80) - 2
                except (AttributeError, OSError):
                    width = 80 - 2

        super().__init__(prog, indent_increment, max_help_position, width)

    # Based on argparse.RawDescriptionHelpFormatter's implementation
    def _fill_text(self, text, width, indent):
        return indent_text(rst_to_text(text, width), prefix=indent)

    # Based on argparse.RawTextHelpFormatter's implementation
    def _split_lines(self, text, width):
        # Render to rST here so rST gets control over wrapping/line breaks.
        return rst_to_text(text, width).splitlines()

    # Emit blank lines between arguments for better readability.  It might seem
    # simpler to override _join_parts() instead, but that's called from two
    # places and we only want to join on newlines for one of those places.
    def add_arguments(self, actions):
        for i, action in enumerate(actions):
            if i != 0:
                # Use " \n" to avoid a completely empty line (e.g. "\n") for
                # the sake ShowBriefHelp.truncate_help()'s heuristic.
                self._add_item(str, [" \n"])

            self.add_argument(action)


def add_default_command(parser):
    """
    Sets the default command to run when none is provided.
    """
    class default_command():
        def run(args):
            parser.print_help()
            return 2

    parser.set_defaults(__command__ = default_command)


def add_subparser(parent_subparsers: _SubParsersAction, *args, **kwargs) -> CustomArgumentParser:
    """
    Add a subparser to a parent subparser.
    """
    # Use the same formatting class for every command for consistency.
    kwargs.setdefault("formatter_class", HelpFormatter)

    return parent_subparsers.add_parser(*args, **kwargs)


SUBPARSER_ATTRIBUTE = '__subparser__'

def add_command_subparsers(subparsers, commands, command_attribute='__command__'):
    """
    Add subparsers for each command module.

    Parameters
    ----------
    subparsers: argparse._SubParsersAction
        The special subparsers action object created by the parent parser
        via `parser.add_subparsers()`.

    commands: list[types.ModuleType]
        A list of modules that are commands that require their own subparser.
        Each module is required to have a `register_parser` function to add its own
        subparser and arguments.

    command_attribute: str, optional
        Optional attribute name for the commands. The default is `__command__`,
        which allows top level augur to run commands directly via `args.__command__.run()`.
    """
    for command in commands:
        # Allow each command to register its own subparser
        subparser = command.register_parser(subparsers)

        subparser.set_defaults(**{
            # Add default attribute for command module
            command_attribute: command,

            # Add a reference to the subparser
            SUBPARSER_ATTRIBUTE: subparser,
        })

        # Use the same formatting class for every command for consistency.
        # Set here to avoid repeating it in every command's register_parser().
        subparser.formatter_class = HelpFormatter

        if not subparser.description and command.__doc__:
            subparser.description = command.__doc__

        # If a command doesn't have its own run() function, then print its help when called.
        if not getattr(command, "run", None):
            add_default_command(subparser)


def InputFile(path: str) -> str:
    """
    Custom type for argparse representing an input file path.
    """
    return path


def InputDir(path: str) -> str:
    """
    Custom type for argparse representing an input directory path.
    """
    return path


class HideAsFalseAction(Action):
    """
    Custom argparse Action that stores False for arguments passed as `--hide*`
    and stores True for all other argument patterns.
    """
    def __call__(self, parser, namespace, values, option_string=None):
        setattr(namespace, self.dest, option_string[2:6] != 'hide')


class ExtendOverwriteDefault(Action):
    """
    Similar to the core argparse ``extend`` action, but overwrites the argument
    ``default``, if any, instead of appending to it.

    Thus, the ``default`` value is not included when the option is given and
    may be a non-list value if desired.
    """
    def __call__(self, parser, namespace, value, option_string = None):
        current = getattr(namespace, self.dest, None)

        if current is parser.get_default(self.dest) or current is None:
            current = []

        setattr(namespace, self.dest, [*current, *value])


def add_validation_arguments(parser: Union[CustomArgumentParser, _ArgumentGroup]):
    """
    Add arguments to configure validation mode of node data JSON files.
    """
    parser.add_argument(
        '--validation-mode',
        dest="validation_mode",
        type=ValidationMode,
        choices=[mode for mode in ValidationMode],
        default=ValidationMode.ERROR,
        help=dedent("""\
            Control if optional validation checks are performed and what
            happens if they fail.

            'error' and 'warn' modes perform validation and emit messages about
            failed validation checks.  'error' mode causes a non-zero exit
            status if any validation checks failed, while 'warn' does not.

            'skip' mode performs no validation.

            Note that some validation checks are non-optional and as such are
            not affected by this setting.
        """))
    parser.add_argument(
        '--skip-validation',
        dest="validation_mode",
        action="store_const",
        const=ValidationMode.SKIP,
        help="Skip validation of input/output files, equivalent to a '--validation-mode'/'validation_mode' value of 'skip'. Use at your own risk!")


# Originally copied from nextstrain/cli/argparse.py in the Nextstrain CLI project¹.
#
# ¹ <https://github.com/nextstrain/cli/blob/4a00d7100eff811eab6df34db73c7f6d4196e22b/nextstrain/cli/argparse.py#L252-L271>
def walk_commands(parser: CustomArgumentParser, command: Optional[Tuple[str, ...]] = None) -> Iterable[Tuple[Tuple[str, ...], CustomArgumentParser]]:
    if command is None:
        command = (parser.prog,)

    yield command, parser

    subparsers = chain.from_iterable(
        action.choices.items()
            for action in parser._actions
             if isinstance(action, _SubParsersAction))

    visited = set()

    for subname, subparser in subparsers:
        if subparser in visited:
            continue

        visited.add(subparser)

        yield from walk_commands(subparser, (*command, subname))
