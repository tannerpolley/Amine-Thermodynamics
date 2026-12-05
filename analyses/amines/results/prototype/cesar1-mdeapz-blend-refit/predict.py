"""Replay the published #458 evaluation methods with a refitted model and local output sink."""

import copy
import csv
import json
import sys
from contextlib import ExitStack
from unittest.mock import patch
from study import OUT, mixture, save, model
import evaluate
import bruder_li
import morlando
import other_blends
import solid_branches
import tong


def read_result(name):
    with (OUT / name).open() as f:
        return list(csv.DictReader(f))


def predict(arm, group):
    fit = json.loads((OUT / (arm + ".json")).read_text())
    params = dict(zip(fit["keys"], fit["x"]))
    groups = {
        "grid": [(evaluate, evaluate.evaluate)],
        "solids": [(solid_branches, solid_branches.calculate)],
        "pressures": [
            (bruder_li, bruder_li.predict),
            (tong, tong.predict),
            (other_blends, other_blends.evaluate),
        ],
        "morlando": [(morlando, morlando.predict)],
    }
    for module, func in groups[group]:
        # C0 is the existing evaluation entry point with no constructor arguments.
        # Route its constructor and CSV sink while preserving the source data reader.
        with ExitStack() as stack:
            stack.enter_context(patch.object(module, "Model", lambda: mixture(params)))
            stack.enter_context(
                patch.object(
                    module,
                    "save",
                    lambda name, rows: save(name.replace("C0_", arm + "_"), rows),
                )
            )
            if module == solid_branches:
                native = model.eq.solve_equilibrium
                retries = []

                def warm(eos, problem):
                    first = native(eos, problem)
                    if first.success:
                        return first
                    nearby = copy.copy(problem)
                    nearby.T = problem.T + 0.05
                    start = native(eos, nearby)
                    final = (
                        native(eos, problem, start=start) if start.success else first
                    )
                    retries.append(
                        dict(
                            T_K=problem.T,
                            initial=first.message,
                            initial_residuals=list(first.residuals),
                            warm_T_K=nearby.T,
                            feed=json.dumps(problem.feed.values, sort_keys=True),
                            final=final.message,
                            final_success=final.success,
                        )
                    )
                    save(arm + "_solid_retries.csv", retries)
                    return final

                stack.enter_context(patch.object(model.eq, "solve_equilibrium", warm))
                stack.enter_context(
                    patch.object(
                        module,
                        "read",
                        lambda name: read_result(name.replace("C0_", arm + "_")),
                    )
                )
            func("C0")


if __name__ == "__main__":
    predict(*sys.argv[1:])
