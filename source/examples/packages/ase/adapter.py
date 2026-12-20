"""Teaching example with a single pair potential for all elements."""


def create_calculator(job):
    from ase.calculators.lj import LennardJones

    if job.get("device", "cpu") != "cpu":
        raise ValueError("This ASE calculator requires the CPU")
    if job.get("charge", 0) != 0 or job.get("multiplicity", 1) != 1:
        raise ValueError("Select charge zero and multiplicity one for the test potential")
    bounds = {"epsilon": (0.000001, 10.), "sigma": (0.1, 5.), "cutoff": (0.5, 20.)}
    options = {"epsilon": .01, "sigma": 1., "cutoff": 3.}
    options.update(job.get("parameters", {}))
    for key, value in options.items():
        if key not in bounds or type(value) not in (float, int) or not bounds[key][0] <= value <= bounds[key][1]:
            raise ValueError("Check the epsilon, sigma and cutoff settings")
    if options["cutoff"] <= options["sigma"]:
        raise ValueError("The cutoff distance must be greater than sigma")
    return LennardJones(epsilon=options["epsilon"], sigma=options["sigma"], rc=options["cutoff"])
