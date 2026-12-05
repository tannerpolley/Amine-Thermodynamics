"""Compare physical CO₂ salting-out overlays on the locked ePC-SAFT wheel."""

import argparse
import csv
import importlib.util
from copy import deepcopy
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.optimize._numdiff import approx_derivative

from analyses.amines import fit, mea, salt
from analyses.amines.model import parameter_values, with_parameter_values
from analyses.amines.wheel import engine_commit, verify

import epcsaft
from epcsaft import equilibrium as eq, regression as reg

HERE = Path(__file__).resolve().parent
PROTOTYPES = HERE.parent
LOADING = PROTOTYPES / "mea-loading-error"
REFERENCE = mea.ROOT / "data/reference/MEA"
WONG = REFERENCE / "observations/liquid_speciation/Wong_2016_physical_CO2_solubility_30wt.csv"
N2O = REFERENCE / "physical_solubility/CO2_physical_from_N2O.csv"
CO2, WATER, MEA, MEAH, CARB = (
    "carbon-dioxide", "water", "monoethanolamine", "protonated-monoethanolamine", "carbamate-anion"
)
PAIRS = [(CO2, species) for species in (MEA, MEAH, CARB)]
ISSUE = "https://github.com/tannerpolley/Amine-Thermodynamics/issues/463"
ROUTE = fit.route_for(mea.FIT_SETS["reported"])


def sibling(folder, file):
    module_spec = importlib.util.spec_from_file_location(folder, PROTOTYPES / folder / file)
    module = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    return module


low = sibling("low-hanging-checks", "run.py")
readiness = sibling("mea-stripper-readiness", "evaluate.py")


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(name, rows):
    rows = list(rows)
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(dict.fromkeys(k for row in rows for k in row)),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def pair_id(pair):
    return f"pair/{'/'.join(sorted(pair))}/k_ij"


def set_kij(mapping, pair, value):
    salt.set_pair(mapping, *pair, salt.k_node(mapping, pair_id(pair), float(value),
                                              dict(source_id="prototype-463", locator=ISSUE)))


def overlay(point, pairs, values):
    point = deepcopy(point)
    for pair, value in zip(pairs, values, strict=True):
        set_kij(point["parameters"], pair, value)
    return point


def controls():
    return {k: p for k, p in readiness.endpoints() if k in ("P0", "PAS-prime")}


def feed(masses, weight, alpha):
    return {MEA: 1., WATER: masses[MEA]/masses[WATER]*(1-weight)/weight, CO2: alpha}


class Physical:
    """Use the same fugacity and concentration basis as the retained ledger."""

    def __init__(self, spec, point):
        self.thermal = spec.thermal
        self.idx = list(spec.parameters.component_ids).index(CO2)
        self.masses = {r["component_id"]: r["fixed"]["molar_mass"]["value"]["magnitude"]
                       for r in point["parameters"]["components"]}
        self.template = next(p for p in spec.problems.values()
                             if p.reactions and len(p.phases) == 2 and p.feed.values.get(CO2, 0) > 0)
        self.wong, self.n2o = [], []
        for r in read_csv(WONG):
            t, w, p, a, c = [float(r[k]) for k in (
                "temperature_K", "mea_mass_fraction", "pressure_Pa",
                "co2_loading_mol_per_mol_mea", "free_co2_concentration_mol_L")]
            vapor = spec.model.state(t, P=p, x={CO2: 1.0}, phase="vapor")
            phi = math.exp(vapor.log_fugacity_coefficient[self.idx])
            md = dict(dataset="Wong", identity=r["observation_id"], T_K=t, wt=w, alpha=a,
                      P_Pa=p, observed_Hc=p*phi/(1000*c), observed_c=c, phi_CO2=phi)
            bubble = low.make_bubble_problem(self.template, t, feed(self.masses, w, a), p)
            self.wong.append((md, low.make_liquid_problem(bubble, p)))
        for r in read_csv(N2O):
            t, w, hc = [float(r[k]) for k in ("temperature_K", "mea_mass_fraction",
                                               "H_CO2_physical_Pa_m3_per_mol")]
            md = dict(dataset="N2O", identity=r["record_id"], source=r["source_key"],
                      T_K=t, wt=w, alpha=0., P_Pa=101325., observed_Hc=hc,
                      observed_Hx=float(r["H_CO2_physical_mole_fraction_Pa"]))
            n = feed(self.masses, w, 0.)
            self.n2o.append((md, {k: v/sum(n.values()) for k, v in n.items()}))
        assert (len(self.n2o), len(self.wong)) == (23, 29)

    def rows(self, mdl, *, wong=True, n2o=True):
        for md, x in self.n2o if n2o else ():
            try:
                state = mdl.state(md["T_K"], P=md["P_Pa"], x=x, phase="liquid")
                hx = md["P_Pa"] * math.exp(state.log_fugacity_coefficient[self.idx])
                yield dict(md, predicted_Hc=hx/state.molar_density, predicted_Hx=hx, status="Available")
            except (RuntimeError, ValueError) as error:
                yield dict(md, status=type(error).__name__, message=str(error))
        for md, problem in self.wong if wong else ():
            try:
                state = low.solve_with_fallback(mdl, problem)
                row = dict(md, status="Available" if state.requested_tolerance_met else "ToleranceMiss",
                           residual=state.convergence.residual, message=state.message)
                if state.molar_densities and state.molar_densities[0] > 0:
                    x = state.phase_mole_fractions(0)
                    rho = state.molar_densities[0]
                    eos_state = mdl.state(md["T_K"], rho=rho, x=x)
                    lnphi = eos_state.log_fugacity_coefficient[self.idx]
                    row.update(predicted_Hc=md["P_Pa"]*math.exp(lnphi)/rho,
                               predicted_c=x[self.idx]*rho/1000, x_CO2=x[self.idx], rho_mol_m3=rho,
                               EOS_P_Pa=eos_state.pressure,
                               **{f"x_{key}": x[list(mdl.component_ids).index(species)]
                                  for key, species in (("MEA", MEA), ("MEAH", MEAH), ("carbamate", CARB),
                                                       ("bicarbonate", "bicarbonate-anion"))})
                yield row
            except (RuntimeError, ValueError) as error:
                yield dict(md, status=type(error).__name__, message=str(error))


def model(mapping, thermal):
    return epcsaft.Mixture(epcsaft.Parameters.from_mapping(mapping), thermochemistry=thermal)


def residuals(rows, fields):
    return np.asarray([
        math.log(row["predicted_"+field]/row["observed_"+field])/0.30
        for row in rows for field in fields if "observed_"+field in row
    ])


def physical_fit():
    point = controls()["P0"]
    spec = ROUTE.bind(point)
    physical = Physical(spec, point)

    def rows(k, *, wong):
        mdl = model(overlay(point, PAIRS, k)["parameters"], spec.thermal)
        records = list(physical.rows(mdl, wong=wong, n2o=not wong))
        if failed := [r for r in records if r["status"] != "Available"]:
            raise RuntimeError(failed)
        return records

    neutral = least_squares(lambda u: residuals(rows([u[0], 0., 0.], wong=False), ("Hc",)),
                            [.05], bounds=(0., 1.), max_nfev=50)
    runs = []
    for start in ([.1, .1], [.7, .3]):
        ions = least_squares(lambda u: residuals(rows([neutral.x[0], *u], wong=True), ("Hc",)),
                             start, bounds=(0., 1.), max_nfev=70)
        runs.append(dict(start=start, k=[float(neutral.x[0]), *ions.x.tolist()], cost=ions.cost,
                         nfev=ions.nfev, optimality=ions.optimality,
                         status=int(ions.status), message=ions.message))
    best = min(runs, key=lambda r: r["cost"])
    fit.save(HERE / "S1-fit.json", dict(wheel=verify(), neutral_cost=neutral.cost,
                                       neutral_status=int(neutral.status), runs=runs, best=best))
    fit.save(HERE / "S1-point.json.gz", overlay(point, PAIRS, best["k"]))
    print("S1", best, flush=True)


def pressure_input(spec):
    base = spec.inputs["observations"]["fitted"]
    fitted = {r["identity"]: r for r in base if r["kind"] == "partial_pressure"}
    inventory = {r["identity"]: r for r in readiness.pressure_inventory(fitted)
                 if r["quantity"] == "CO2 partial pressure"}
    templates, _ = mea.pressure_inputs(mea.PRESSURE_INPUTS)
    return fitted, inventory, templates


def record_for(spec, source, template, templates, alpha):
    T = source["T_K"]
    C = min(templates, key=lambda C: abs(C + 273.15 - T))
    request = mea.source_feed_request(
        min(templates[C], key=lambda item: abs(item[0] - alpha))[1],
        dict(source["coordinates"], CO2_loading=alpha),
    )
    return mea.pressure_record(spec, template, source["identity"], request, source["observed"],
                               source["source"], "CO2 partial pressure")


def fit_rows(spec):
    fitted, inventory, templates = pressure_input(spec)
    ledger = [r for r in read_csv(LOADING / "objective-residuals.csv")
              if r["arm"] == "PAS-prime" and r["selected"] == "True"]
    native = {r["identity"]: r for r in spec.inputs["observations"]["fitted"]}
    scale_rows = {r["identity"]: r for r in read_csv(LOADING / "pressure-scales.csv")}
    observations = []
    for row in ledger:
        identity = row["identity"]
        source = scale_rows.get(identity)
        if source and (identity not in native or source["loading"] != source["retained_loading"]):
            record = record_for(spec, inventory[identity], next(iter(fitted.values())),
                                templates, float(source["loading"]))
        else:
            record = native[identity]
        assert math.isclose(float(row["observed"]), record["arguments"]["observed"], rel_tol=1e-10), row
        observations.append(spec.observation(record))
    assert len(ledger) == 417
    weights = np.sqrt([float(r["weight"]) for r in ledger])
    return ledger, observations, weights


def apply_coordinates(point, physical_coordinates):
    values = {
        mea.target_identity(point["parameters"], family, target): value*factor
        for q, value in zip(point["coordinates"], physical_coordinates, strict=True)
        for family, target, factor in q["targets"]
    }
    return with_parameter_values(point["parameters"], values)


def run_joint(label):
    control = controls()
    s1 = fit.read(HERE / "S1-fit.json")["best"]["k"]
    point = overlay(control["PAS-prime"], PAIRS, s1)
    widths = {r["parameter"]: (float(r["lower"]), float(r["upper"]))
              for r in read_csv(LOADING / "parameters.csv")
              if r["arm"] == "PAS-prime" and r["selected"] == "True"}
    current = parameter_values(point["parameters"])
    for q in point["coordinates"]:
        q.update(origin=current[q["identity"]], bounds=widths[q["identity"]])
    point["coordinates"].extend(dict(identity=pair_id(pair), origin=k, scale=.1, bounds=[0., 1.],
                                     targets=[["k_ij", list(pair), 1.]])
                                for pair, k in zip(PAIRS, s1, strict=True))
    chart = point["coordinates"]
    spec = ROUTE.bind(point)
    physical = Physical(spec, point)
    native_chart = spec.coordinates()
    ledger, observations, weights = fit_rows(spec)
    observed = np.asarray([float(r["observed"]) for r in ledger])
    log = np.asarray([r["residual_form"] == "log_ratio" for r in ledger])
    scales = np.asarray([o.scale for o in observations])
    origin, scale, lower, upper = (np.asarray(x) for x in zip(*[
        [q["origin"], q["scale"], *q["bounds"]] for q in chart], strict=True))
    bounds = ((lower-origin)/scale, (upper-origin)/scale)
    start = np.zeros(len(chart)) if label == "A" else np.clip(
        np.r_[(np.asarray([parameter_values(control["P0"]["parameters"])[q["identity"]]
                           for q in chart[:11]])-origin[:11])/scale[:11],
              (np.asarray([s1[0]*.7, .15, .30])-origin[11:])/scale[11:]], *bounds)

    def thermo(u):
        return model(apply_coordinates(point, origin+scale*u), spec.thermal)

    def physical_r(u):
        rows = list(physical.rows(thermo(u)))
        if failed := [r for r in rows if r["status"] != "Available"]:
            raise RuntimeError(failed)
        return residuals(rows, ("Hc",))

    cache = {}
    failures = []
    history = []

    def evaluate(u):
        if tuple(u) != cache.get("u"):
            try:
                native = reg.differentiate(spec.parameters, native_chart, observations,
                                           optimizer=u, thermochemistry=spec.thermal)
                predictions = np.asarray(native.predictions)
                rr = (predictions-observed)/scales
                rr[log] = np.log(predictions[log]/observed[log])
                rr *= weights
                pr = physical_r(u)
                jj = np.asarray(native.residual_optimizer_gradient).reshape(len(rr), len(u))
                cache.update(u=tuple(u), residual=np.r_[rr, pr], jacobian=jj*weights[:, None])
                history.append(dict(cost=float((rr@rr+pr@pr)/2), native_cost=float(rr@rr/2),
                                    physical_cost=float(pr@pr/2), optimizer=u.tolist()))
                print(label, len(history), *[round(history[-1][k], 5)
                      for k in ("cost", "native_cost", "physical_cost")], flush=True)
            except (ValueError, RuntimeError) as error:
                failures.append(dict(u=u.tolist(), message=str(error)))
                fit.save(HERE / f"S2-{label}-trials.json", dict(history=history, failures=failures))
                raise
            fit.save(HERE / f"S2-{label}-trials.json", dict(history=history, failures=failures))
        return cache["residual"]

    def jac(u):
        evaluate(u)
        p = approx_derivative(physical_r, u, method="2-point", abs_step=2e-4,
                              bounds=bounds, f0=cache["residual"][len(ledger):])
        return np.vstack((cache["jacobian"], p))

    result = least_squares(evaluate, start, jac=jac, bounds=bounds, max_nfev=75,
                           ftol=1e-9, xtol=1e-8, gtol=1e-7, x_scale="jac")
    endpoint = deepcopy(point)
    endpoint["parameters"] = apply_coordinates(point, origin+scale*result.x)
    for q, value in zip(endpoint["coordinates"], origin+scale*result.x, strict=True):
        q["origin"] = float(value)
    assert all(parameter_values(endpoint["parameters"])[k] == v
               for k, v in current.items() if k not in {
                   mea.target_identity(point["parameters"], family, target)
                   for q in chart for family, target, _ in q["targets"]})
    fit.save(HERE / f"S2-{label}-point.json.gz", endpoint)
    replay_spec = ROUTE.bind(endpoint)
    _, replay_obs, replay_weights = fit_rows(replay_spec)
    replay_native = [reg.predict(replay_spec.model, row) for row in replay_obs]
    assert all(row.status.name == "Available" and row.requested_tolerance_met for row in replay_native)
    replay = np.r_[[r.residual*w for r, w in zip(replay_native, replay_weights, strict=True)],
                   residuals(list(physical.rows(replay_spec.model)), ("Hc",))]
    relative = abs((replay@replay/2)/result.cost-1)
    fit.save(HERE / f"S2-{label}-fit.json", dict(
        wheel=verify(), status=int(result.status), message=result.message, cost=result.cost,
        replay_cost=float(replay@replay/2), native_replay_cost=float(replay[:417]@replay[:417]/2),
        physical_replay_cost=float(replay[417:]@replay[417:]/2),
        replay_relative_error=relative, replay_passed=bool(relative <= 1e-8),
        evaluations=result.nfev, optimality=result.optimality,
        active_bounds=result.active_mask.tolist(), initial=history[0],
        coordinates={q["identity"]: q["origin"] for q in endpoint["coordinates"]},
        residuals=[dict(identity=r["identity"], observed=float(r["observed"]), weight=float(r["weight"]),
                        prediction=p.value, residual=p.convergence.residual if p.convergence else None,
                        weighted_residual=value, status=p.status.name)
                   for r, p, value in zip(ledger, replay_native, replay[:417], strict=True)],
    ))


def point_for(arm):
    if arm in ("P0", "PAS-prime"):
        return controls()[arm]
    if arm == "S1":
        return fit.read(HERE / "S1-point.json.gz")
    return fit.read(HERE / f"S2-{selected_start()}-point.json.gz")


def selected_start():
    results = {label: fit.read(HERE / f"S2-{label}-fit.json") for label in ("A", "B")}
    passed = {label: result for label, result in results.items() if result["replay_passed"]}
    best = min(r["replay_cost"] for r in passed.values())
    tied = {label: r for label, r in passed.items() if (r["replay_cost"]-best)/best <= 1e-8}
    return min(tied, key=lambda label: (tied[label]["status"] <= 0, tied[label]["evaluations"]))


def probe():
    p = controls()["P0"]
    sp = ROUTE.bind(p)
    physical = Physical(sp, p)
    md, pb = physical.wong[-1]
    parent = eq.solve_equilibrium(sp.model, pb)
    x, rho = parent.phase_mole_fractions(0), parent.molar_densities[0]
    results = {}
    for pair in PAIRS:
        variants = []
        for kij in (0., .5, 1.):
            mdl = model(overlay(p, [pair], [kij])["parameters"], sp.thermal)
            state = mdl.state(md["T_K"], rho=rho, x=x)
            variants.append(dict(kij=kij, log_phi_CO2=state.log_fugacity_coefficient[physical.idx]))
        assert len({r["log_phi_CO2"] for r in variants}) == 3
        results[pair_id(pair)] = variants
    fit.save(HERE / "engine-probe.json", dict(wheel=verify(), engine=engine_commit(),
                                             T_K=md["T_K"], rho_mol_m3=rho,
                                             x=dict(zip(sp.parameters.component_ids, x, strict=True)),
                                             pairs=results))
    print(results, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=("probe", "S1", "S2"))
    cli.add_argument("label", nargs="?", choices=("A", "B"))
    args = cli.parse_args()
    if args.stage == "S2":
        run_joint(args.label)
    else:
        {"probe": probe, "S1": physical_fit}[args.stage]()
