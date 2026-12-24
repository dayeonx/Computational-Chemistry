"""
300 K MD of DFE in the water box with MACE-OFF23 and the vacuum settings: box at 0.997 g/cm3, NVT, NVE check, NVT production.
Input : build/box_<start>.traj (--start, --seed and other options)
Output: nvt_prod/<start>_seed<N>/settings.json, box.json, equil_nvt.log, vacf_nve.traj, vacf_nve.log, prod.traj, prod.log
"""
import argparse
import json
import os
import time

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
from ase import units
from ase.constraints import FixCom
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.md.langevin import Langevin
from ase.md.nptberendsen import NPTBerendsen
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from ase.md.verlet import VelocityVerlet

N_DFE = 8


def parse_args():
    p = argparse.ArgumentParser(description="물 속 DFE MD replica 1개 실행")
    p.add_argument("--start", choices=["gauche", "anti"], required=True)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--T", type=float, default=300.0)
    p.add_argument("--dt", type=float, default=1.0, help="timestep (fs). 진공과 같게. NVE drift로 확인")
    p.add_argument("--friction", type=float, default=0.01, help="Langevin 마찰 (1/fs). 진공과 같게")
    p.add_argument("--density", type=float, default=0.997, help="0) 상자 밀도 (g/cm3), 300 K 실험값")
    p.add_argument("--npt-ps", type=float, default=0.0, help="0보다 크면 밀도 대신 NPT로 상자 크기 결정 (느림)")
    p.add_argument("--nvt-ps", type=float, default=5.0, help="1) NVT 평형화 (ps)")
    p.add_argument("--vacf-ps", type=float, default=5.0, help="2) NVE 구간 (ps). 0이면 생략")
    p.add_argument("--prod-ps", type=float, default=100.0, help="3) 생산 (ps)")
    p.add_argument("--save-fs", type=float, default=10.0, help="생산 저장 간격 (fs). 진공과 같게")
    p.add_argument("--model", default="small")
    p.add_argument("--dtype", default="float32", choices=["float32", "float64"])
    p.add_argument("--threads", type=int, default=3, help="4개 동시 실행 시 3이 가장 빠름 (test_run 벤치마크)")
    p.add_argument("--resume", action="store_true")
    p.add_argument("--outroot", default="nvt_prod")
    return p.parse_args()


def density(atoms):
    return atoms.get_masses().sum() / units.mol / (atoms.get_volume() * 1e-24)


def say(msg):
    print(msg, flush=True)


def main():
    a = parse_args()
    from mace.calculators import mace_off
    import torch
    torch.set_num_threads(a.threads)
    torch.set_num_interop_threads(1)

    rundir = os.path.join(a.outroot, f"{a.start}_seed{a.seed}")
    os.makedirs(rundir, exist_ok=True)
    prod_path = os.path.join(rundir, "prod.traj")
    with open(os.path.join(rundir, "settings.json"), "w") as f:
        json.dump(vars(a), f, indent=2)

    calc = mace_off(model=a.model, device="cpu", default_dtype=a.dtype)
    rng = np.random.default_rng(a.seed if not a.resume else a.seed + 1000)
    dt = a.dt * units.fs
    friction = a.friction / units.fs
    save_every = max(1, round(a.save_fs / a.dt))
    nsteps = lambda ps: round(ps * 1000 / a.dt)
    n_prod = nsteps(a.prod_ps)

    def langevin(atoms, logname):
        return Langevin(atoms, timestep=dt, temperature_K=a.T, friction=friction, fixcm=False, rng=rng,
                        logfile=os.path.join(rundir, logname), loginterval=save_every)

    if a.resume and os.path.exists(prod_path):
        frames = Trajectory(prod_path)
        n_done = len(frames)
        atoms = frames[-1]
        frames.close()
        n_prod_left = max(0, n_prod - (n_done - 1) * save_every)
        atoms.calc = calc
        atoms.set_constraint(FixCom())
        say(f"[resume] {n_done} 프레임 ({(n_done - 1) * a.save_fs / 1000:.1f} ps) -> "
            f"{n_prod_left * a.dt / 1000:.1f} ps 더 돌림")
    else:
        atoms = read(f"build/box_{a.start}.traj")
        atoms.calc = calc

        if a.npt_ps > 0:
            MaxwellBoltzmannDistribution(atoms, temperature_K=a.T, rng=rng)
            Stationary(atoms)
            npt = NPTBerendsen(atoms, timestep=dt, temperature_K=a.T, taut=100 * units.fs,
                               pressure_au=1.01325 * units.bar, taup=1000 * units.fs,
                               compressibility_au=4.57e-5 / units.bar,
                               logfile=os.path.join(rundir, "npt.log"), loginterval=save_every)
            vols = []
            npt.attach(lambda: vols.append(atoms.get_volume()), interval=save_every)
            npt.run(nsteps(a.npt_ps))
            L = float(np.mean(vols[len(vols) // 2:])) ** (1 / 3)
            atoms.set_cell([L] * 3, scale_atoms=True)
            how = f"NPT {a.npt_ps} ps 뒤쪽 절반 평균 부피"
        else:
            V = atoms.get_masses().sum() / units.mol / a.density * 1e24
            L = V ** (1 / 3)
            atoms.set_cell([L] * 3, scale_atoms=True)
            how = f"실험 밀도 {a.density} g/cm3"
        box = {"L_A": L, "density_g_cm3": density(atoms), "how": how,
               "n_water": (len(atoms) - N_DFE) // 3, "n_atoms": len(atoms)}
        with open(os.path.join(rundir, "box.json"), "w") as f:
            json.dump(box, f, indent=2)
        say(f"0) 상자: L = {L:.3f} A, 밀도 {box['density_g_cm3']:.3f} g/cm3 ({how}), 물 {box['n_water']}개")

        MaxwellBoltzmannDistribution(atoms, temperature_K=a.T, rng=rng)
        Stationary(atoms)
        atoms.set_constraint(FixCom())
        t0 = time.time()
        langevin(atoms, "equil_nvt.log").run(nsteps(a.nvt_ps))
        sec = (time.time() - t0) / max(1, nsteps(a.nvt_ps))
        say(f"1) NVT 평형화 {a.nvt_ps} ps 완료: {sec * 1000:.0f} ms/step -> 생산 {a.prod_ps} ps 예상 "
            f"{sec * n_prod / 3600:.1f} 시간")

        if a.vacf_ps > 0:
            vtraj = Trajectory(os.path.join(rundir, "vacf_nve.traj"), "w")
            nve = VelocityVerlet(atoms, timestep=dt, logfile=os.path.join(rundir, "vacf_nve.log"),
                                 loginterval=1)

            def write_dfe():
                sub = atoms.copy()
                sub.set_constraint()
                vtraj.write(sub[:N_DFE])

            nve.attach(write_dfe, interval=1)
            nve.run(nsteps(a.vacf_ps))
            vtraj.close()
            d = np.loadtxt(os.path.join(rundir, "vacf_nve.log"), skiprows=1)
            slope = np.polyfit(d[:, 0], d[:, 1], 1)[0] * 1000
            say(f"2) NVE {a.vacf_ps} ps 완료: 총 에너지 drift {slope:.2f} meV/ps "
                f"(원자당 {slope / len(atoms):.4f}), 평균 T {d[:, 4].mean():.0f} K")
        n_prod_left = n_prod

    if n_prod_left > 0:
        md = langevin(atoms, "prod.log")
        traj = Trajectory(prod_path, "a" if a.resume else "w")
        state = {"skip_first": a.resume}

        def write_frame():
            if state["skip_first"]:
                state["skip_first"] = False
                return
            traj.write(atoms.copy())

        md.attach(write_frame, interval=save_every)
        md.run(n_prod_left)
        traj.close()
        say(f"3) 생산 완료 -> {prod_path}")


if __name__ == "__main__":
    main()
