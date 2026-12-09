"""Regenerate one model arm, preserving native trial and observation order."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import warnings

import assessment as a
import calibration as cal
import solids
from epcsaft import DomainWarning


def experimental_partition(arm, index, total):
    m = cal.mixture(cal.coefficients(arm))
    return a.properties(a.precursor_model(m), m, partition=(index, total))


def calculate(arm, workers):
    m = cal.mixture(cal.coefficients(arm))
    model = a.precursor_model(m)
    grid, grid_tpd = a.fluid(model)
    print(f"{arm}: {len(grid_tpd)} grid parent searches", flush=True)
    if workers == 1:
        properties, experiments = a.properties(model, m)
    else:
        with ProcessPoolExecutor(
            max_workers=workers, mp_context=get_context("fork")
        ) as pool:
            partitions = list(
                pool.map(
                    experimental_partition,
                    [arm] * workers,
                    range(workers),
                    [workers] * workers,
                )
            )
        properties = sorted(
            (r for rows, _ in partitions for r in rows), key=lambda r: r["observation"]
        )
        experiments = sorted(
            (r for _, rows in partitions for r in rows),
            key=lambda r: (r["state"], r["pressure_factor"]),
        )
    print(f"{arm}: {len(experiments)} fluid experimental parent searches", flush=True)
    nmr, fixed = a.fixed_observations(model, m)
    cases, states, caloric, duty_tpd = a.duty(model, arm)
    cal.dump_tpd(arm, grid_tpd + experiments + fixed + duty_tpd)
    for name, rows in dict(
        grid=grid,
        properties=properties,
        nmr=nmr,
        duty=cases,
        duty_states=states,
        caloric=caloric,
    ).items():
        cal.write(f"{arm}_{name}.csv", rows)
    print(f"{arm}: phase census and duty retained", flush=True)

    onsets, roots, affinity = solids.calculate(m)
    cal.write(f"{arm}_onsets.csv", onsets)
    cal.write(f"{arm}_solid_roots.csv", roots)
    cal.dump(f"{arm}_solid_affinity.json.gz", affinity)
    print(f"{arm}: retained all phase, observable and duty rows", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=cal.ARMS)
    parser.add_argument("--workers", type=int, choices=(1, 2, 3), default=1)
    args = parser.parse_args()
    # Source temperatures outside original reaction windows remain in the
    # ledgers. Suppress repeated EOS notices while retaining numerical misses.
    warnings.filterwarnings("ignore", category=DomainWarning)
    calculate(args.arm, args.workers)
