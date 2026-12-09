"""Extract axial ensemble statistics and the saved Fig. 4(a) trace."""
import pickle
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np

root = Path(__file__).parent
m, kb = 171*1.67e-27, 1.38e-23
with ZipFile(sys.argv[1]) as archive:
    def load(name):
        return pickle.loads(archive.read(f"Data Upload/code/data/{name}.pkl"))
    params = load("parametersoot_sim_delta_t_full")
    mot = load("parametersmot_sim")
    oot = load("resultsoot_sim_delta_t_full")
    entries = [(0., mot, load("resultsmot_sim"))]
    entries += [(float(key), params[key], result) for key, result in oot.items()]
    summary, curves, centered, conditions = [], [], [], []
    for key, p, result in entries:
        r, v, t = result["rs"], result["vs"], result["ts"]
        temp = m/kb * v[:,:,2]**2
        width = r[:,:,2]**2
        a, b = temp.mean(axis=1), np.sqrt(width.mean(axis=1))
        n = len(a)
        summary.append((key, a.mean(), a.std()/np.sqrt(n), b.mean(), b.std()/np.sqrt(n)))
        survival = np.logical_and.accumulate(np.linalg.norm(r, axis=2)<.001, axis=1)
        curves.extend(zip(np.full(len(t),key), t+p["dt"], temp.mean(axis=0),
                          np.sqrt(width.mean(axis=0)), survival.mean(axis=0)))
        centered.extend(zip(np.full(len(t),key), t+p["dt"],
                            r[:,:,2].mean(axis=0), r[:,:,2].std(axis=0)))
        conditions.append((key,p["shift"].get("delta_t",0),n,p["Nt"],p["dt"],p["substeps"],
                           p["T"],*p["sigma_x"],*p["r0"],*p["v0"],p["shift"]["w"],
                           p["shift"]["S"],p["shift"]["delta"],p["cooling"]["w"],
                           p["cooling"]["S"],p["cooling"]["delta"],*np.diag(p["dBdr"]),
                           int(p["gravity"])))
    for name, rows, header in (
        ("archive_summary",summary,"switch_key,T_K,T_sem_K,R_m,R_sem_m"),
        ("archive_time",curves,"switch_key,elapsed_s,T_K,rms_z_m,survival"),
        ("archive_centered_time",centered,"switch_key,elapsed_s,mean_z_m,centered_rms_z_m"),
        ("archive_parameters",conditions,"switch_key,tau_s,atoms,records,record_s,substeps,T0_K,sigma_x_m,sigma_y_m,sigma_z_m,x0_m,y0_m,z0_m,vx0_m_s,vy0_m_s,vz0_m_s,aux_waist_m,aux_S,aux_detuning_linewidth,cooling_waist_m,cooling_S,cooling_detuning_linewidth,Gxx_T_m,Gyy_T_m,Gzz_T_m,gravity")):
        np.savetxt(root/(name+".csv"),rows,delimiter=",",header=header,comments="")
    trace=load("cumulative_force_results")
    (root/"archive_obe_normalization.txt").write_text(str(trace["F_MOT"][2])+"\n")
    force=trace["cF"].sum(axis=1)
    ratio=force[:,2]/trace["F_MOT"][2]
    np.savetxt(root/"archive_obe.csv",np.c_[trace["t"]/trace["gamma_ge"], ratio],
               delimiter=",",header="elapsed_s,cumulative_force_ratio_z",comments="")
    print("OBE end, 100 ns, 1 us:",ratio[-1],np.interp([1e-7,1e-6],trace["t"]/trace["gamma_ge"],ratio))
