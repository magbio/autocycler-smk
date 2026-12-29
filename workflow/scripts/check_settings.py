"""Check a settings file against the schema, and explain each problem and how to correct it."""
from difflib import get_close_matches

import yaml
from jsonschema import Draft202012Validator

TYPES = {"integer": "a whole number", "number": "a number", "string": "text", "boolean": "true or false",
         "array": "a list", "object": "a section"}


def find_line(node, path):
    """Return the line of a setting in the YAML file."""
    line = 1
    for name in path:
        if isinstance(node, yaml.SequenceNode):
            node = node.value[name]
            line = node.start_mark.line + 1
            continue
        for key, value in reversed(node.value):
            if key.value == str(name):
                node, line = value, key.start_mark.line + 1
                break
    return line


def find_repeated(node, place=()):
    """Find settings that are written twice in the same section. YAML uses only the last one."""
    if isinstance(node, yaml.MappingNode):
        lines = {}
        for key, value in node.value:
            line = key.start_mark.line + 1
            if key.value in lines:
                yield line, (*place, key.value), lines[key.value]
            lines[key.value] = line
            yield from find_repeated(value, (*place, key.value))


def show(value):
    """Write a value as in a settings file."""
    if isinstance(value, list):
        return "[" + ", ".join(show(item) for item in value) + "]"
    if is_quoted_number(value) or value == "":
        return f'"{value}"'
    return "null" if value is None else str(value)


def is_quoted_number(value):
    return isinstance(value, str) and value.lstrip("-").replace(".", "", 1).isdecimal()


def list_settings(rule):
    """List the settings of a section, without retired ones and those the command sets itself."""
    return ", ".join(name for name, setting in rule["properties"].items()
                     if not setting.get("deprecated") and not setting.get("readOnly"))


def describe_allowed(rule):
    """Describe the allowed values, for example: a number above 0 and below 1."""
    if "enum" in rule:
        return "one of: " + ", ".join(value for value in rule["enum"] if isinstance(value, str))
    if "enum" in rule.get("items", {}):
        return "a list of different names from: " + ", ".join(rule["items"]["enum"])
    types = [rule["type"]] if isinstance(rule["type"], str) else rule["type"]
    text = " or ".join(TYPES[name] for name in types if name != "null")
    if "not" in rule:  # The only use in the schema: not a multiple of 2.
        text = text.replace("a whole", "an odd whole")
    if "minimum" in rule and "maximum" in rule:
        text += f" from {rule['minimum']} to {rule['maximum']}"
    else:
        text += " and".join(f" {words} {rule[limit]}" for limit, words in (
            ("minimum", "of at least"), ("exclusiveMinimum", "above"),
            ("maximum", "up to"), ("exclusiveMaximum", "below")) if limit in rule)
    return text + (", or null" if "null" in types else "")


def check_settings(path, schema_path):
    """Return a text with all problems of a settings file, or None if it has none."""
    with schema_path.open(encoding="utf-8") as handle:
        schema = yaml.safe_load(handle)
    with path.open(encoding="utf-8") as handle:
        settings = yaml.safe_load(handle)
        handle.seek(0)
        tree = yaml.compose(handle)
    if not isinstance(settings, dict):
        raise ValueError(f"{path} contains no settings. Write them as in config/config.yaml")
    problems = {}
    for error in Draft202012Validator(schema).iter_errors(settings):
        rule, place = error.schema, list(error.absolute_path)
        if error.validator == "required":  # Settings that are not in the file keep their default.
            continue
        if error.validator == "additionalProperties":
            for name in error.instance:
                if name in rule["properties"]:
                    continue
                similar = get_close_matches(str(name), list_settings(rule).split(", "), 1)
                problems[(*place, name)] = [
                    "Problem:  this setting does not exist",
                    *(f'Correct:  did you mean "{match}"?' for match in similar),
                    f"Allowed:  {list_settings(rule)}"]
        elif rule.get("type") == "object":
            problems[tuple(place)] = [
                "Problem:  this is a section, but it has no settings below it",
                "Correct:  add settings below it, or remove it",
                f"Allowed:  {list_settings(rule)}"]
        else:
            quotes = ", without quotes" if is_quoted_number(error.instance) else ""
            default = f" (default: {show(rule['default'])})" if "default" in rule else ""
            problems[tuple(place)] = [
                f"Problem:  the value {show(error.instance)} is not valid",
                f"Correct:  use {describe_allowed(rule)}{quotes}{default}"]
    messages = [(find_line(tree, place), place, lines) for place, lines in problems.items()]
    messages += [(line, place, [
        f"Problem:  this name is already used in line {first_line}, and only the last one counts",
        "Correct:  write it only once"]) for line, place, first_line in find_repeated(tree)]
    if not messages:
        return None
    return "\n\n".join([
        f"{path} has {len(messages)} problem{'s' if len(messages) > 1 else ''}:",
        *(f"Line {line}: {'.'.join(map(str, place))}\n  " + "\n  ".join(lines)
          for line, place, lines in sorted(messages, key=lambda message: message[0])),
        "All settings are described in config/README.md."])
