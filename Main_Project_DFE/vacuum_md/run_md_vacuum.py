"""
300 K Langevin MD of one DFE molecule in vacuum with MACE-OFF23 (one replica = start structure + seed): equilibration, production, NVE.
Input : start_gauche.traj or start_anti.traj (--start, --seed and other options)
Output: runs/<start>_seed<N>/settings.json, prod.traj, prod.log, vacf_nve.traj, vacf_nve.log
"""
import argparse
import json
import os
import time

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from ase import units
from ase.constraints import FixCom
from ase.io import read
from ase.io.trajectory import Trajectory
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary, ZeroRotation
from ase.md.verlet import VelocityVerlet


def parse_args():
    p = argparse.ArgumentParser(description="진공 DFE MD replica 1개 실행")
    p.add_argument("--start", choices=["gauche", "anti"], required=True, help="시작 구조")
    p.add_argument("--seed", type=int, required=True, help="초기 속도와 Langevin 난수 seed (replica마다 다르게)")
    p.add_argument("--T", type=float, default=300.0, help="온도 (K)")
    p.add_argument("--dt", type=float, default=1.0,
                   help="timestep (fs). 테스트(test_run)에서 NVE 에너지 drift가 dt 0.5 fs와 1.0 fs 모두 "
                        "1 meV/ps 미만이라 1.0 fs 사용 (C-H 진동 주기 약 11 fs의 1/10)")
    p.add_argument("--friction", type=float, default=0.01,
                   help="Langevin 마찰 계수 (1/fs). 주의: 수업 코드의 friction=0.05는 ASE 시간 단위라 약 0.005 1/fs")
    p.add_argument("--equil-ps", type=float, default=20.0, help="평형화 길이 (ps)")
    p.add_argument("--prod-ps", type=float, default=500.0, help="생산 길이 (ps)")
    p.add_argument("--save-fs", type=float, default=10.0, help="생산 구간 저장 간격 (fs)")
    p.add_argument("--vacf-ps", type=float, default=20.0, help="VACF용 NVE 구간 길이 (ps). 0이면 생략")
    p.add_argument("--model", default="small", help="MACE-OFF23 모델 크기")
    p.add_argument("--device", default="cpu")
    p.add_argument("--dtype", default="float32", choices=["float32", "float64"],
                   help="MACE 계산 정밀도. 테스트에서 float32도 에너지 보존이 float64와 같고 약 25%% 빨라서 float32 사용")
    p.add_argument("--threads", type=int, default=2, help="이 replica가 쓸 CPU 스레드 수")
    p.add_argument("--startdir", default=".", help="start_gauche.traj / start_anti.traj 가 있는 폴더")
    p.add_argument("--resume", action="store_true", help="기존 prod.traj 마지막 프레임부터 이어서 실행")
    return p.parse_args()


def main():
    a = parse_args()
    from mace.calculators import mace_off

    rundir = f"runs/{a.start}_seed{a.seed}"
    os.makedirs(rundir, exist_ok=True)
    prod_path = os.path.join(rundir, "prod.traj")

    with open(os.path.join(rundir, "settings.json"), "w") as f:
        json.dump(vars(a), f, indent=2)

    import torch
    torch.set_num_threads(a.threads)
    calc = mace_off(model=a.model, device=a.device, default_dtype=a.dtype)
    rng = np.random.default_rng(a.seed)

    dt = a.dt * units.fs
    friction = a.friction / units.fs
    save_every = max(1, round(a.save_fs / a.dt))
    n_equil = round(a.equil_ps * 1000 / a.dt)
    n_prod = round(a.prod_ps * 1000 / a.dt)

    if a.resume and os.path.exists(prod_path):
        frames = Trajectory(prod_path)
        n_done_frames = len(frames)
        atoms = frames[-1]
        frames.close()
        steps_done = (n_done_frames - 1) * save_every
        n_equil = 0
        n_prod_left = max(0, n_prod - steps_done)
        print(f"[resume] {prod_path}: {n_done_frames} 프레임, {steps_done * a.dt / 1000:.1f} ps 완료 "
              f"-> {n_prod_left * a.dt / 1000:.1f} ps 남음")
    else:
        atoms = read(os.path.join(a.startdir, f"start_{a.start}.traj"))
        atoms.pbc = False
        MaxwellBoltzmannDistribution(atoms, temperature_K=a.T, rng=rng)
        Stationary(atoms)
        ZeroRotation(atoms)
        n_prod_left = n_prod
    atoms.calc = calc

    atoms.set_constraint(FixCom())

    if n_equil > 0:
        md = Langevin(atoms, timestep=dt, temperature_K=a.T, friction=friction, fixcm=False, rng=rng,
                      logfile=os.path.join(rundir, "equil.log"), loginterval=save_every)
        t0 = time.time()
        md.run(n_equil)
        sec_per_step = (time.time() - t0) / n_equil
        print(f"평형화 완료: {a.equil_ps} ps, {sec_per_step * 1000:.1f} ms/step "
              f"-> 생산 {a.prod_ps} ps 예상 {sec_per_step * n_prod / 3600:.1f} 시간")

    if n_prod_left > 0:
        md = Langevin(atoms, timestep=dt, temperature_K=a.T, friction=friction, fixcm=False, rng=rng,
                      logfile=os.path.join(rundir, "prod.log"), loginterval=save_every)
        traj = Trajectory(prod_path, "a" if a.resume else "w", atoms)

        state = {"skip_first": a.resume}

        def write_frame():
            if state["skip_first"]:
                state["skip_first"] = False
                return
            traj.write()

        md.attach(write_frame, interval=save_every)
        md.run(n_prod_left)
        traj.close()
        print(f"생산 완료 -> {prod_path}")

    if a.vacf_ps > 0:
        n_vacf = round(a.vacf_ps * 1000 / a.dt)
        vacf_traj = Trajectory(os.path.join(rundir, "vacf_nve.traj"), "w", atoms)
        nve = VelocityVerlet(atoms, timestep=dt,
                             logfile=os.path.join(rundir, "vacf_nve.log"), loginterval=1)
        nve.attach(vacf_traj.write, interval=1)
        nve.run(n_vacf)
        vacf_traj.close()
        print(f"NVE/VACF 구간 완료 -> {rundir}/vacf_nve.traj")


if __name__ == "__main__":
    main()
