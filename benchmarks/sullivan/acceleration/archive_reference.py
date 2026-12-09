"""Evaluate the field and force definitions shipped in the Zenodo Fig. 2 script."""
import ast
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np


def main(archive, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with ZipFile(archive) as source:
        code = source.read("Data Upload/code/figure_2_OOT_force_phase_space.py").decode()
    names = set(
        "make_shift_beams make_cooling_beams effective_B get_B_field shift_B "
        "sat_params sublevel_coefficients scattering_rate_partial "
        "cooling_scattering_rate cooling_force_average jacobian".split()
    )
    functions = [node for node in ast.parse(code).body
                 if isinstance(node, ast.FunctionDef) and node.name in names]
    assert {node.name for node in functions} == names
    tau = 2 * np.pi
    k_ge = tau * 100 * 25068.222
    k_es = tau * 100 * (34350.65 - 25068.222)
    gamma_ge = tau * 29.13e6
    gamma_es = 3e7
    hbar, c, eps = 1.0545718e-34, 299792458., 8.854187817e-12
    mass = 174 * 1.660539e-27
    w = .01
    ns = dict(np=np, Dict=dict, NDArray=np.ndarray, tau=tau, hbar=hbar, c=c, eps=eps,
              muB=9.27401e-28, gF_e=1.035, k_ge=k_ge, k_es=k_es, gamma_ge=gamma_ge,
              gamma_es=gamma_es, w=w, x0=1/k_ge,
              vec_to_spin1=np.array([[1/np.sqrt(2), 1j/np.sqrt(2), 0], [0, 0, 1],
                                     [-1/np.sqrt(2), 1j/np.sqrt(2), 0]]),
              I_sat_es=hbar*c*k_es**3*(gamma_es/3)/(12*np.pi),
              I_sat_ge=hbar*c*k_ge**3*gamma_ge/(12*np.pi))
    exec(compile(ast.Module(body=functions, type_ignores=[]), "archived_fig2", "exec"), ns)
    shift = ns["make_shift_beams"](w, 480, np.full(4, 10.), eta=0)
    no_shift = ns["make_shift_beams"](w, 0, np.full(4, 10.), eta=0)
    cool = ns["make_cooling_beams"](S=.01)
    slope = np.real(ns["jacobian"](lambda r: ns["get_B_field"](shift)(r, 0), np.zeros(3))[1, 2])
    grad = np.diag([-.5, -.5, 1]) * slope
    configs = [(np.zeros((3, 3)), shift), (grad, no_shift)]

    def accel(z, v, config):
        b, aux = config
        return ns["cooling_force_average"](np.array([0., 0., z]), np.array([0., 0., v]), b, aux, cool)[2] / mass

    positions = np.linspace(-2*w, 2*w, 100)
    velocities = gamma_ge/k_ge * np.linspace(-2, 2, 90)
    records = [(z/w, v, *[accel(z, v, model) for model in configs])
               for z in positions for v in velocities]
    np.savetxt(output/"archive_map.csv", records, delimiter=",",
               header="z_over_w,v_m_s,a_oot_m_s2,a_mot_m_s2", comments="")
    records = []
    for z in positions:
        zeros = []
        for model in configs:
            lo, hi = velocities[0], velocities[-1]
            for _ in range(39):
                x = (lo + hi)/2
                if accel(z, x, model) > 0:
                    lo = x
                else:
                    hi = x
            zeros.append((lo + hi)/2)
        records.append((z/w, *zeros))
    np.savetxt(output/"archive_zero.csv", records, delimiter=",",
               header="z_over_w,oot_v_m_s,mot_v_m_s", comments="")
    derivatives = []
    for model in configs:
        kappa_m = (accel(-1e-6, 0, model) - accel(1e-6, 0, model))/2e-6
        damping_m = (accel(0, -1e-4, model) - accel(0, 1e-4, model))/2e-4
        derivatives.append((kappa_m, damping_m))
    np.savetxt(output/"archive_derivatives.csv", derivatives, delimiter=",",
               header="restoring_per_mass_s-2,damping_per_mass_s-1", comments="")
    print(f"Archived grid ±{velocities[-1]:.9f} m/s, power {shift['P']:.9f} W, axial gradient {slope/100:.9f} G/cm")


if __name__ == "__main__":
    main(*sys.argv[1:3])
