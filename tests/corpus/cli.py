_POSITIONAL = {
    "factor": ("--variable",),
    "roots": ("--variable",),
    "transcendental": ("--variable",),
    "series": ("--variable", "--order"),
    "asymptotic_series": ("--variable", "--order"),
    "laurent_series": ("--variable", "--right", "--negative-order", "--order"),
    "series_coefficient": ("--variable", "--right"),
}


def arguments(argv):
    """Translate recorded lmcas_cli arguments, excluding the executable."""
    command = argv[0]
    if command == "differentiate":
        # The derivative constructor already binds its coordinate and domain.
        # Using diff would additionally assume the free coordinate is real.
        return ["eval", *argv[1:]]
    if command not in _POSITIONAL:
        return argv

    result = ["solve" if command == "transcendental" else command, argv[1]]
    options = argv[2:]
    for name in _POSITIONAL[command]:
        while name in options:
            index = options.index(name)
            result.append(options[index + 1])
            del options[index:index + 2]
    result.extend(options)
    return result
