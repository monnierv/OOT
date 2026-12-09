"""Evaluate the trajectory definitions shipped in the Zenodo Fig. 2 script."""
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
        "cooling_scattering_rate cooling_force_average jacobian get_trajectory".split()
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
    ns = dict(m_Yb=mass, np=np, Dict=dict, NDArray=np.ndarray, tau=tau, hbar=hbar, c=c, eps=eps,
              muB=9.27401e-28, gF_e=1.035, k_ge=k_ge, k_es=k_es, gamma_ge=gamma_ge,
              gamma_es=gamma_es, w=w, x0=1/k_ge,
              vec_to_spin1=np.array([[1/np.sqrt(2), 1j/np.sqrt(2), 0], [0, 0, 1],
                                     [-1/np.sqrt(2), 1j/np.sqrt(2), 0]]),
              I_sat_es=hbar*c*k_es**3*(gamma_es/3)/(12*np.pi),
              I_sat_ge=hbar*c*k_ge**3*gamma_ge/(12*np.pi))
    exec(compile(ast.Module(body=functions, type_ignores=[]), "archived_fig2", "exec"), ns)
    shift = ns["make_shift_beams"](w, 480, np.full(4, 10.), delta_t=50/gamma_ge, eta=0)
    no_shift = ns["make_shift_beams"](w, 0, np.full(4, 10.), delta_t=50/gamma_ge, eta=0)
    cool = ns["make_cooling_beams"](S=.01)
    slope = np.real(ns["jacobian"](lambda r: ns["get_B_field"](shift)(r, 0), np.zeros(3))[1, 2])
    grad = np.diag([-.5, -.5, 1]) * slope
    configs = [(np.zeros((3, 3)), shift), (grad, no_shift)]

    records = []
    for j, (gradient, auxiliary) in enumerate(configs):
        for v0 in np.linspace(0.,20.,11):
            t, r, v = ns["get_trajectory"](
                .050, np.array([0.,0.,-2*w]), np.array([0.,0.,v0]),
                gradient, auxiliary, cool, Nt=400)
            capture = abs(r[-1,2]/w)<.5
            records.extend((j,v0,time,z,vz,int(capture)) for time,z,vz in zip(t,r[:,2],v[:,2]))
    np.savetxt(output/"archive_trajectories.csv",records,delimiter=",",
               header="mode_0_oot_1_mot,v0_m_s,t_s,z_m,v_m_s,captured",comments="")


if __name__ == "__main__":
    main(*sys.argv[1:3])
