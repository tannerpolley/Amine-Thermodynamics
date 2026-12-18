"""Paper 2 calibration owners for the conditional nonlinear pilot."""

from importlib import import_module
import numpy as np
from analyses.amines import fit, wheel
from analyses.amines.flagship_uq import Native, Chart, axis, term, table
from analyses.pz import pz, run


def piperazine(stack):
    folder = pz.RESULTS / "reported/extension-4"
    archive = pz.load(folder / "fit.json.gz")
    job = pz.load(folder / "job.json.gz")
    if not wheel.evaluates(archive["wheel"]) or archive["active_count"] != len(job["active"]):
        raise ValueError("PZ Round 4 producer or active cuts")
    route = stack.enter_context(pz.route_context(retained_evaluation=True))
    point = archive["endpoint"]
    spec = route.bind(point)
    rows = spec.inputs["observations"]["fitted"]

    def cuts(s):
        return [
            run.witness_cut(route, s, state, job["scale"], state.get("verified_omit_trace"))
            for state in job["active"]
        ]

    obj = Native(
        "pz",
        point,
        route,
        spec,
        rows,
        [spec.observation(r) for r in rows],
        archive["report"]["final_cost"],
        spec.spec["optimizer"],
        "reported/extension-4, MDEA inorganic donor",
        cuts(spec),
    )
    obj.cut_rows = cuts
    obj.alt = [q["origin"] for q in job["point"]["coordinates"]]
    obj.extra.update(
        archive_hash=fit.fingerprint(archive),
        expected_data=archive["report"]["data_cost"],
        expected_penalty=archive["report"]["stability_cost"],
        stability_terms=len(obj.cuts),
        cut_hash=fit.fingerprint(job),
        cut_scale=job["scale"],
    )
    return obj


class Solid(Chart):
    """The native Fosbøl two-column OLS, conditional on the archived liquid."""

    def __init__(self, name, stack):
        owner = import_module("analyses.paper2.pz-round4-benchmark-sle.run")
        record = pz.load(owner.HERE / "round4_solid_laws.json")
        if not wheel.evaluates(record["wheel_sha256"]):
            raise ValueError("solid law producer")
        endpoint = pz.load(pz.checked(owner.ROUND4, record["liquid_endpoint_sha256"]))["endpoint"]
        route = stack.enter_context(pz.route_context(retained_evaluation=True))
        self.liquid = owner.fosbol.from_spec(route.bind(endpoint), endpoint)
        source = owner.fosbol.read_rows(owner.FOSBOL_DATA, record["fosbol_table_sha256"])
        subset = [r for r in source if r["table"] == "1" and r["solid"] == name]
        self.T = np.array([float(r["T_K"]) for r in subset])
        self.wt = np.array([float(r["w_PZ"]) for r in subset])
        self.A = np.column_stack((np.ones_like(self.T), 1 / self.T))
        self.y = np.array([self.liquid.lnq(t, w)[name] for t, w in zip(self.T, self.wt, strict=True)])
        rows = [
            term(f"{r['panel']}/{r['row']}", name, "lnQ", r["w_PZ"], 1, y, T_K=t)
            for r, y, t in zip(subset, self.y, self.T, strict=True)
        ]
        a, b, _ = record["law_abc"][name]
        se = record["solids"][name]["conditional_standard_error"]
        coords = [
            axis("a", a, (None, None), se["a"]),
            axis("b_K", b, (None, None), se["b_K"], "K"),
        ]
        super().__init__(
            name,
            coords,
            rows,
            None,
            dict(
                liquid=record["liquid_endpoint_sha256"],
                ice=record["law_abc"]["ice"],
                source=record["fosbol_table_sha256"],
            ),
            dict(method="lstsq"),
        )
        self.lo[:], self.hi[:] = -np.inf, np.inf
        ref = [
            r
            for r in table(owner.HERE / "solid_fit_cross_validation.csv")
            if r["solid"] == name and r["parameters"] == "2"
        ]
        np.testing.assert_allclose(
            [[float(r["a"]), float(r["b"])] for r in ref],
            np.tile(self.x, (len(rows), 1)),
            rtol=0,
            atol=0,
        )
        self.expected = float(np.linalg.norm(self.A @ self.x - self.y) ** 2 / 2)

    def row_weight_hash(self):
        # lnQ is computed by the liquid EOS and can differ by a ULP across CPUs.
        return fit.fingerprint([{k: v for k, v in r.items() if k != "observed"} for r in self.rows])

    def evaluate(self, x, w, free, fixed, status):
        from scipy.optimize import brentq

        yhat = self.A @ x
        r = self.result(
            x,
            (yhat - self.y) * w,
            self.A[:, free] * self.scale[free] * w[:, None],
            yhat,
            status,
            fixed=fixed,
            usable=True,
        )
        onset = [
            brentq(
                lambda temp: self.liquid.lnq(temp, stock)[self.name] - x[0] - x[1] / temp,
                t - 20,
                t + 20,
                xtol=1e-6,
            )
            for t, stock in zip(self.T, self.wt, strict=True)
        ]
        r["metrics"] = {"onset_MAE_K": float(np.mean(abs(self.T - onset)))}
        return r

    def replay(self):
        return self.evaluate(self.x, self.ones, np.ones(2, bool), None, "replayed")

    def solve(self, start, w, fixed=None):
        x = start.copy()
        free = np.arange(2) != fixed
        target = self.y - self.A[:, ~free] @ x[~free]
        x[free] = np.linalg.lstsq(self.A[w > 0][:, free], target[w > 0], rcond=None)[0]
        return self.evaluate(x, w, free, fixed, "OLS")


class Blend(Chart):
    """Austgen Table III. Rebuild the unloaded 2+2 M stock for each trial."""

    def __init__(self):
        owner = self.owner = import_module("analyses.paper2.nonpz-blends.run")
        record = pz.load(owner.TRANSFER / "blend-fit.json.gz")
        if not wheel.evaluates(record["wheel"]):
            raise ValueError("blend producer")
        (arm,) = (r for r in record["fits"] if r["arm"] == "three pairs")
        self.names = ("mea", "mdea")
        self.base, _, _ = owner.SUITE["prepared_blend"](owner.BASE["load_reported_models"](), self.names)
        self.pairs = owner.CROSS["BLEND_PAIRS"]
        coords = [
            axis("/".join(pair), v, (-1.0, 1.0)) for pair, v in zip(self.pairs, arm["cross"], strict=True)
        ]
        raw = owner.observations(self.base, self.names)
        rows = [
            term(
                str(r["source_row"]),
                "Austgen III",
                "partial_pressure",
                f"Austgen/{r['T_K']}",
                1,
                r["observed_kPa"],
                T_K=r["T_K"],
                alpha=r["alpha"],
            )
            for r in raw
        ]
        super().__init__(
            "MEA+MDEA",
            coords,
            rows,
            arm["cost"],
            "MEA P0 + MDEA A, no SO",
            dict(max_nfev=80, diff_step=1e-4),
        )
        self.extra["archive_hash"] = fit.fingerprint(arm)
        self.alt = arm["trials"][0]["k"]

    def model(self, x):
        return self.owner.bind(self.base, self.pairs, x)

    def values(self, x):
        solved = list(self.owner.source_solves(self.model(x), self.names))
        if failed := [r for _, (r, _, _) in solved if r["status"] != "available"]:
            raise ValueError(failed)
        pred = np.array([r["p_CO2_kPa"] for _, (r, _, _) in solved])
        return np.log(pred / [r["observed"] for r in self.rows]), pred

    def replay(self):
        r, p = self.values(self.x)
        J = np.column_stack(
            [(self.values(self.x + d)[0] - self.values(self.x - d)[0]) / 2e-4 for d in np.eye(3) * 1e-4]
        )
        return self.result(self.x, r, J, p, "replayed")

    def solve(self, start, w, fixed=None):
        free = np.arange(3) != fixed

        def expand(u):
            x = start.copy()
            x[free] = u
            return x

        res = self.owner.CROSS["least_squares"](
            lambda u: np.sqrt(w) * self.values(expand(u))[0],
            start[free],
            bounds=(-1.0, 1.0),
            **self.controls,
        )
        x = expand(res.x)
        _, p = self.values(x)
        return self.result(
            x,
            res.fun,
            res.jac,
            p,
            res.status,
            fixed=fixed,
            usable=res.success,
            solver_cost=res.cost,
            message=res.message,
            iterations=res.nfev,
        )


class Cesar(Chart):
    def __init__(self):
        here = wheel.ROOT / "analyses/paper2/cesar1-round4"
        arm = pz.load(here / "C4-heat.json")
        coords = [
            axis(k, v, (lo, hi), unit="K" if k.endswith(":s") else "1")
            for k, v, lo, hi in zip(arm["keys"], arm["x"], arm["lower"], arm["upper"], strict=True)
        ]
        prior = wheel.ROOT / "analyses/amines/results/prototype/cesar1-epcsaft-vs-enrtl"
        loaded = table(prior / "hartono2021.csv")
        groups = [
            (
                "Hartono_partial",
                "partial_pressure",
                [r for r in loaded if r["table"] == "5"],
            ),
            ("Hartono_unloaded", "pressure", table(prior / "hartono2013.csv")),
            ("Fosbol_T3", "affinity", table(prior / "fosbol2011.csv")),
            (
                "Hartono_heat",
                "heat",
                [r for r in loaded if r["property"] == "minus_dH_kJ_mol_CO2"],
            ),
        ]
        rows = []
        for g, k, records in groups:
            for i, r in enumerate(records, 1):
                block = (
                    "Hartono2021/" + r["T_K"]
                    if "value" in r
                    else f"Hartono2013/{round(float(r['T_C']))}"
                    if "T_C" in r
                    else "Fosbol2011"
                )
                rows.append(
                    term(
                        f"{g}/{i}",
                        g,
                        k,
                        block,
                        1 / len(records),
                        r.get("value", r.get("P_kPa", 0)),
                        source=r,
                    )
                )
        replay = table(here / "C4-heat_start0_replay.csv")
        if [r["identity"] for r in rows] != [r["block"] + "/" + r["source_row"] for r in replay]:
            raise ValueError("C4 row order")
        super().__init__(
            "C4-heat",
            coords,
            rows,
            arm["cost"],
            "AMP A + PZ extension-4, fixed Round 4 solid laws",
            dict(ftol=2e-6, xtol=1e-6, gtol=1e-6),
        )
        self.extra.update(
            archive_hash=fit.fingerprint(arm),
            retained_residual_cost=sum(float(r["weighted_residual"]) ** 2 / 2 for r in replay),
        )
        self.alt = arm["start"]

        self.reference = np.array([float(r["weighted_residual"]) for r in replay])
        self.bind(here, groups[-1][-1])

    def bind(self, here, heat):
        """Bind native solved-state actions to current donors without loading historical wheel guards."""
        import sys
        from types import SimpleNamespace
        from unittest.mock import patch

        from importlib.util import module_from_spec, spec_from_file_location

        # The archived declarations import siblings by unqualified names. Keep
        # them local, including when another owner has already imported model.
        package = "analyses.amines.results.prototype."
        with patch.object(sys, "path", list(sys.path)), patch.dict(sys.modules):
            model = import_module(package + "cesar1-epcsaft-vs-enrtl.model")
            sys.modules["model"] = model
            sys.modules["fit_blend"] = import_module(package + "cesar1-epcsaft-vs-enrtl.fit_blend")
            study = import_module(package + "cesar1-mdeapz-blend-refit.study")
            evaluate = import_module(package + "cesar1-epcsaft-vs-enrtl.evaluate")
            assert [r["source"] for r in self.rows] == [
                *study.PRESS,
                *study.prior.vle,
                *study.prior.solid,
                *heat,
            ]
            donors = {}
            for key, path in {
                "pz": pz.RESULTS / "reported/extension-4/fit.json.gz",
                "amp": wheel.ROOT / "analyses/amines/results/move/amp/reported/fit/A.json.gz",
                "mea": wheel.ROOT / "analyses/amines/results/move/mea/reported/fit/A.json.gz",
            }.items():
                record = pz.load(path)
                if not wheel.evaluates(record["wheel"]):
                    raise ValueError(f"unsupported donor: {key}")
                donors[key] = dict(point=record["endpoint"])
            blending = model.sle.blending
            with patch.dict(blending.AMINE_IDS, pz=model.PZ):
                base = blending.assemble_blend(donors, "amp", "pz")
            # Round 4 shares the neutral-reference charge between the cations.
            ratios = base["neutral_ref"]["solute_molality_ratios"]
            z = {
                c["component_id"]: c["fixed"]["charge_number"]["value"]["magnitude"]
                for c in base["mapping"]["components"]
            }
            cations = [k for k in ratios if z[k] > 0 and k != "hydronium-cation"]
            balance = -sum(z[k] * r for k, r in ratios.items() if k not in cations)
            for k in cations:
                ratios[k] = balance / sum(z[j] for j in cations)
            if abs(sum(z[k] * r for k, r in ratios.items())) > 1e-14:
                raise ValueError("CESAR1 neutral reference")
            laws = pz.load(here / "solid_laws.json")
            self.extra.update(donor_hash=fit.fingerprint(donors), laws_hash=fit.fingerprint(laws))

            def mixture(changes):
                with patch.object(model, "base", lambda: base):
                    m = study.mixture(changes)
                m.liquid.laws = laws
                return m

            self.cal = SimpleNamespace(
                study=study,
                SLE=model.sle,
                CO2=model.CO2,
                mixture=mixture,
                joint=SimpleNamespace(heat_rows=heat, evaluate=evaluate),
            )
            sys.modules["calibration"] = self.cal
            spec = spec_from_file_location("cesar_actions", here / "uncertainty.py")
            self.native = module_from_spec(spec)
            spec.loader.exec_module(self.native)

    def replay(self):
        r, J = self.native.exact_jacobian(self.ids, self.x)
        np.testing.assert_allclose(r, self.reference, rtol=0, atol=1e-8)
        return self.result(
            self.x,
            r,
            J,
            self.predictions(r),
            "replayed",
            max_replay_error=float(np.max(abs(r - self.reference))),
        )

    def printed_metrics(self, x):
        """Re-evaluate the signed packet tables outside the calibration objective."""
        import sys
        from unittest.mock import patch

        cal = self.cal
        model = cal.study.model
        cal.PRIOR = cal.study.SRC.parent / "cesar1-joint-heat-dicarbamate"
        cal.AMP, cal.PZ, cal.W = model.AMP, model.PZ, model.W
        cal.STOCK = {cal.AMP: 0.266, cal.PZ: 0.128}
        cal.read = table
        cal.point = lambda: pz.load(pz.RESULTS / "reported/extension-4/fit.json.gz")["endpoint"]
        with patch.dict(
            sys.modules,
            calibration=cal,
            study=cal.study,
            model=model,
            evaluate=cal.joint.evaluate,
            fit_blend=cal.study.prior,
        ):
            cal.GROUPS = import_module(
                "analyses.amines.results.prototype.cesar1-epcsaft-vs-enrtl.morlando"
            ).GROUPS
            assessment = import_module("analyses.paper2.cesar1-round4.assessment")
            solids = import_module("analyses.paper2.cesar1-round4.solids")
        mixture = cal.mixture(dict(zip(self.ids, x, strict=True)))
        blend = assessment.precursor_model(mixture)
        rows, _ = assessment.properties(blend, mixture, tpd_enabled=False)
        reference = table(wheel.ROOT / "analyses/paper2/cesar1-round4/C4-heat_properties.csv")
        errors = {}
        for r, archived in zip(rows, reference, strict=True):
            if (r["metric"], r["status"], r["observation"], r["in_comparison"]) != (
                archived["metric"],
                archived["status"],
                int(archived["observation"]),
                archived["in_comparison"] == "True",
            ):
                raise ValueError("C4 comparison population changed")
            if r["in_comparison"]:
                errors.setdefault(r["metric"], []).append(100 * (r["predicted"] / r["observed"] - 1))
        metrics = {}
        for name, values in errors.items():
            metrics[name + "/AARD_pct"] = float(np.mean(np.abs(values)))
            metrics[name + "/bias_pct"] = float(np.mean(values))
        # Use the property-only replay from cesar1-round4/replay.py. This is
        # conditional on the archived phase basis and makes no new TPD claim.
        water = {
            float(r["T_K"]): {"total_latent_J_mol": float(r["total_latent_J_mol"])}
            for r in table(assessment.HOT.HERE / "water_closure.csv")
        }
        with patch.dict(assessment.HOT.SUITE, stability=lambda *args, **kwargs: None):
            cases, _, _ = assessment.HOT.screen(blend, cal.STOCK, self.name, water)
        for case in cases:
            for component in ("des", "sens", "vap", "total"):
                key = f"Q_{component}_GJ_t"
                metrics[f"{case['T_strip_K']}/{key}"] = case[key]
        onsets, _, _ = solids.calculate(mixture)
        unloaded = [r for r in onsets if r["cohort"] == "Fosbol_T3"]
        metrics["T3/MAE_K"] = float(np.mean([abs(r["observed_K"] - r["T_first_K"]) for r in unloaded]))
        metrics["T3/matches"] = sum(r["first_solid"] == r["observed_solid"] for r in unloaded)
        for r in onsets:
            if r["cohort"] == "loaded" and r["alpha"] in (0, 0.35):
                metrics[f"loaded/{r['alpha']}/K"] = r["T_first_K"]
        return metrics

    def predictions(self, r):
        pred = []
        for row, v in zip(self.rows, r, strict=True):
            d = v / np.sqrt(row["weight"])
            if row["kind"] == "heat":
                pred.append(row["observed"] * (1 + d))
            elif row["kind"] == "affinity":
                pred.append(d)
            else:
                pred.append(row["observed"] * np.exp(d))
        return pred

    def solve(self, start, w, fixed=None):
        from functools import lru_cache

        free = np.arange(5) != fixed

        def expand(u):
            x = start.copy()
            x[free] = u
            return x

        @lru_cache(maxsize=1)
        def ev(u):
            return self.native.exact_jacobian(self.ids, expand(u))

        root = np.sqrt(w)
        from scipy.optimize import least_squares

        res = least_squares(
            lambda u: root * ev(tuple(u))[0],
            start[free],
            jac=lambda u: root[:, None] * ev(tuple(u))[1][:, free],
            bounds=(self.lo[free], self.hi[free]),
            **self.controls,
        )
        return self.result(
            expand(res.x),
            res.fun,
            res.jac,
            self.predictions(res.fun / root),
            res.status,
            fixed=fixed,
            usable=res.success,
            solver_cost=res.cost,
            message=res.message,
            iterations=res.nfev,
        )


def branch_diagnosis(obj, point):
    """Replay the lower carbamate-diameter point and inspect its switching PZ cut."""
    from epcsaft import regression as reg

    direction = np.insert(point["projected_gradient"], point["index"], 0.0)
    direction /= np.linalg.norm(direction)
    probes = []
    for h in (0.0, 1e-7, -1e-7, 1e-5, -1e-5):
        x = np.asarray(point["x"]) + h * direction * obj.scale
        spec = obj.route.bind(obj.complete(x))
        data = pz.calibration_replay(spec)
        cuts = [reg.predict(spec.model, item) for item in obj.cut_rows(spec)]
        if data["cost"] is None or any(v.status.name != "Available" for v in cuts):
            raise ValueError("unavailable PZ branch replay")
        penalty = np.array([v.residual for v in cuts])
        probes.append(dict(h=h, x=x.tolist(), data_cost=data["cost"], penalty_cost=float(penalty @ penalty / 2),
                           scaled_cut_4=float(penalty[3])))
    return dict(probes=probes, **pz_supplied_check(obj, point["x"], probes[1]["x"]))


def pz_supplied_check(obj, x, neighbor):
    """Evaluate the neighbor's liquid directly, without reoptimizing its composition."""
    from epcsaft import regression as reg
    from analyses.pz.phase_pz import PreparedBank

    def parent(v):
        spec = obj.route.bind(obj.complete(np.asarray(v)))
        cut = obj.cut_rows(spec)[3]
        return spec, cut, reg.predict(spec.model, cut)

    _, _, other = parent(neighbor)
    deep = min((t for t in other.stability.report.trials if t.resolved_descent),
               key=lambda t: t.quantities["tpd_over_rt"])
    witness = dict(kind=deep.phase.kind.name, support=list(deep.phase.support),
                   composition=list(deep.composition), packing=float(np.exp(deep.split_coordinates[-1])))
    result = []
    for v in (x, obj.x):
        spec, cut, pred = parent(v)
        bank = PreparedBank(spec, [witness])
        problem = cut.problem
        problem.pressure = type(problem.pressure).fixed(pred.solved.pressure)
        trial = bank.minimum(cut, problem, pred.solved, bank.support(cut))
        if trial["evaluated"] != 1 or not pred.solved.requested_tolerance_met:
            raise ValueError(trial)
        result.append(dict(native=pred.stability.raw_minimum, supplied=trial["minimum"],
                           pressure_Pa=pred.solved.pressure, max_residual=max(map(abs, pred.solved.residuals))))
    return dict(witness=witness, pinned=result[0], reference=result[1])
