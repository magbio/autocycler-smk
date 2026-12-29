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
    if tuple(selected) == ("plassembler",):
        raise ValueError("Plassembler assembles only plasmids. Select at least one other assembler")
    return tuple(selected)


def get_subsample_count(settings):
    count = settings.get("subsample", {}).get("count", 2)
    if type(count) is not int or count < 2:
        raise ValueError("The number of read subsets must be an integer of at least 2")
    return count


def get_chromosome_settings(settings):
    """Return the number of large chromosomes, and their minimum length in % of the genome size."""
    count = settings.get("chromosomes", 1)
    if type(count) is not int or count < 1:
        raise ValueError("The number of chromosomes (--chromosomes or quality_check.chromosomes) "
                         "must be an integer of at least 1")
    percent = settings.get("min_chromosome_percent")
    if percent is None:
        # A broken small chromosome is a small part of the genome, so the limit is stricter.
        percent = 80 if count == 1 else 90
    if type(percent) not in (int, float) or not 0 <= percent <= 100:
        raise ValueError("The minimum length of the chromosomes (--min-chromosome-percent or "
                         "quality_check.min_chromosome_percent) must be between 0 and 100")
    return count, percent


def select_tool(value, tool):
    if value is True or value == "on":
        return tool
    if value is False:
        return "off"
    if value not in (tool, "off"):
        raise ValueError(f"Expected {tool} or off, got {value!r}")
    return value
