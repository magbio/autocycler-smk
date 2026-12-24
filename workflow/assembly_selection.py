DEFAULT_ASSEMBLERS = ("plassembler", "raven", "myloasm", "miniasm", "flye", "metamdbg")
SUPPORTED_ASSEMBLERS = DEFAULT_ASSEMBLERS


def get_selected_assemblers(settings):
    selected = settings.get("selected_assemblers", DEFAULT_ASSEMBLERS)
    if not isinstance(selected, (list, tuple)) or not selected:
        raise ValueError("Select at least one assembler")
    for assembler in selected:
        if assembler not in SUPPORTED_ASSEMBLERS:
            raise ValueError(f"Unknown assembler {assembler!r}; choose from {', '.join(SUPPORTED_ASSEMBLERS)}")
    if len(set(selected)) != len(selected):
        raise ValueError("Assembler names must be unique")
    return tuple(selected)


def get_subsample_count(settings):
    count = settings.get("subsample", {}).get("count", 2)
    if type(count) is not int or count < 2:
        raise ValueError("The number of read subsets must be an integer of at least 2")
    return count


def select_tool(value, tool):
    if value is True or value == "on":
        return tool
    if value is False:
        return "off"
    if value not in (tool, "off"):
        raise ValueError(f"Expected {tool} or off, got {value!r}")
    return value
