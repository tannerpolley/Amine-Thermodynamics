"""Check numerical coverage, caloric units and shared parameter ownership."""

from collections import Counter
import math
import sys

from evaluate import Arm, AMP, CO2, WATER, HERE, FIT_SET, fit, parameter_values, rows
from analyses.amines.wheel import verify


def reference_water_cp(T):
    """IAPWS R6-95(2018) ideal-gas contribution, Eq. 5 and Table 1."""
    modes = [(0.012436,1.28728967),(0.97315,3.53734222),(1.27950,7.74073708),
             (0.96956,9.24437796),(0.24873,27.5075105)]
    tau = 647.096/T
    return 461.51805*0.018015268 * (4.00632 + sum(
        n*(x:=gamma*tau)**2*math.exp(-x)/(1-math.exp(-x))**2 for n,gamma in modes))


def physical_check(arm):
    T, w, a, P, step = 353.15, .30, .30, 500_000.0, .05
    problem = arm.problem(T,w,a,P)
    center = arm.caloric(problem,P)[0]
    lo = arm.caloric(arm.problem(T-step,w,a,P),P)[0]["H_J"]
    hi = arm.caloric(arm.problem(T+step,w,a,P),P)[0]["H_J"]
    mass = sum(n*arm.masses[s] for s,n in problem.feed.values.items())
    fd = (hi-lo)/(2*step*mass*1000)
    native = center["Cp_eq_kJ_kg_K"]
    assert abs(fd-native)<0.0001,(fd,native)
    w_probe = 403.15
    shomate = arm.thermal.component_intervals[arm.ids.index(WATER)][0].correlation.form
    A,B,C,D,E,*_ = shomate.coefficients
    t = w_probe/1000
    water_cp = A+B*t+C*t*t+D*t**3+E/(t*t)
    reference = reference_water_cp(w_probe)
    assert abs(water_cp-reference)<.002, (water_cp,reference)
    selected = next(d for d in rows(f"{arm.label}-duty.csv") if float(d["w_AMP"])==.30)
    alpha_swing = float(selected["alpha_rich"])-float(selected["alpha_lean"])
    amp_record = arm.thermal.component_intervals[arm.ids.index(AMP)][0].correlation.form
    anchor_shift = 164.0 - amp_record.coefficients[0]
    delta_q_sens = anchor_shift*10/(alpha_swing*arm.masses[CO2]*1e6)
    return dict(native_cp_kJ_kg_K=native, finite_difference_cp_kJ_kg_K=fd,
                water_cp_403_15_J_mol_K=water_cp, iapws_water_cp_403_15_J_mol_K=reference,
                amp_cp_298_15_J_mol_K=amp_record.coefficients[0],
                hypothetical_Andreeva_anchor_shift_Q_sens_GJ_t=delta_q_sens)


def check(display_exit):
    a0, selection = fit.retained_endpoint(FIT_SET)
    pointer = fit.read(HERE/"selection.json")
    a1 = fit.read(HERE/f"A1-start-{pointer['start']}.json.gz")["endpoint"]
    same_reactions = {"R1","R2","R3","AMP-dissociation"}
    for group,reactions in a0["reactions"].items():
        assert [r for r in reactions if r["name"] in same_reactions] == [
            r for r in a1["reactions"][group] if r["name"] in same_reactions]
    old, new = (parameter_values(a["parameters"]) for a in (a0,a1))
    assert old.keys()==new.keys()
    changed = [k for k,v in old.items() if abs(v-new[k])>1e-12]
    assert all(AMP in k or "carbamate-anion" in k for k in changed)
    for label, point, n in (("A0",a0,120),("A1",a1,140)):
        envelope = rows(f"{label}-envelope.csv")
        assert len(envelope)==n
        assert Counter(r["status"] for r in envelope)=={"available":n}
        assert Counter(r["liquid_Cp_status"] for r in envelope)=={"Available":n}
        assert Counter(r["liquid_H_status"] for r in envelope)=={"Available":n}
        for case in rows(f"{label}-duty.csv"):
            assert case["status"]=="available"
            total = sum(float(case[f"Q_{term}_GJ_t"]) for term in ("des","vap","sens"))
            assert math.isclose(total,float(case["Q_total_GJ_t"]),abs_tol=1e-12)
    report = dict(wheel=verify(), reported_fit_fingerprint=selection["endpoint_fingerprint"],
                  displays_check_exit=display_exit, frozen_parameters=len(old)-len(changed),
                  A0=physical_check(Arm("A0",a0)), A1=physical_check(Arm("A1",a1)))
    fit.save(HERE/"verification.json",report)


if __name__ == "__main__":
    check(int(sys.argv[1]))
