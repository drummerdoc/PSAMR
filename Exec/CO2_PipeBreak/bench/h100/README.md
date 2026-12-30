# H100 round (Olivia GH200)

The H100 is the target platform; peart's RTX PRO 6000 Blackwell (double precision derated) is for development. Most of the GPU review (Dec 2026) was measured on peart, where the hot kernels were limited by the double-precision rate. On the H100 the October runs found the same kernels limited by registers and latency instead (`Exec/EOS_Surrogate/RESULTS.md`, Olivia GPU half). This round re-times on the H100 every conclusion whose evidence is Blackwell-only. Olivia setup notes (modules, partitions, one checkout per architecture): `../OLIVIA.md`.

## Commands

Olivia cannot reach peart (peart is behind the VPN), so the bundle and the results travel by hand. CUDA builds must run on a GH200 (accel) node, not a CPU node; every script below runs on one and sets the environment and launch itself, as in Marc's working PeleLMeX job (`module --quiet purge; module load NRIS/GPU CUDA/12.6.0 OpenMPI/5.0.3-GCC-13.3.0`, the cxi/ofi settings, `SLURM_MEM_PER_*` unset, one rank started with `srun --gpu-bind=single:1 ... stdbuf -oL -eL`).

Once, on a login node, in bash:

```bash
cd ~/src && git clone git@github.com:drummerdoc/PSAMR.git PSAMR-gh200 && cd PSAMR-gh200 && git checkout high-order
cd ~/src && [ -d amrex ] || git clone git@github.com:AMReX-Codes/amrex.git; cd amrex && git fetch && git checkout 65db2e4e6
mkdir -p ~/h100data && tar xzf ~/h100_bundle.tgz -C ~/h100data     # the bundle copied from peart by hand
```

(If `PSAMR-gh200` already exists: `cd ~/src/PSAMR-gh200 && git checkout high-order && git pull`.)

Then submit the three jobs, chained so each starts only if the one before succeeded:

```bash
cd ~ && b=$(sbatch --parsable ~/src/PSAMR-gh200/Exec/CO2_PipeBreak/bench/h100/build.sbatch)
t=$(sbatch --parsable --dependency=afterok:$b ~/src/PSAMR-gh200/Exec/CO2_PipeBreak/bench/h100/time.sbatch)
sbatch --dependency=afterok:$t ~/src/PSAMR-gh200/Exec/CO2_PipeBreak/bench/h100/prof.sbatch
```

`build.sbatch` asks for one GH200 for up to 4 h with 64 cores and 180 GB (`--mem-per-gpu`), and compiles 32 files at a time (the `PS_MT_INLINE` build needs about 62 GB for one file; the six builds together take 1 to 2 h). If the queue refuses that request, build interactively instead, in an allocation long enough for it, then submit only the other two:

```bash
salloc --partition=accel --time=04:00:00 --ntasks=1 --cpus-per-task=64 --mem-per-gpu=180G --gpus=1 --account=nn12019k
bash ~/src/PSAMR-gh200/Exec/CO2_PipeBreak/bench/h100/build.sbatch      # on the node; ends with DONE_BUILD in ~/h100out/build.log
```

When `squeue --me` is empty, still on Olivia:

```bash
python3 ~/src/PSAMR-gh200/Exec/CO2_PipeBreak/bench/h100/read.py ~/h100out > ~/h100out/summary.txt
tar czf ~/h100out.tgz --exclude='*.ex' --exclude='chk*' --exclude='plt*' --exclude='*.ncu-rep' --exclude='*.nsys-rep' -C ~ h100out
```

and bring `~/h100out.tgz` back by hand (to the Mac or to peart).

Each job writes its own log in `~/h100out` (`build.log`, `time.log`, `prof.log`) and ends it with `DONE_BUILD`, `DONE_TIME` or `DONE_PROF`. Settings that can be overridden by environment: `PSAMR_GPU_TREE` (default `~/src/PSAMR-gh200`), `H100_DATA` (`~/h100data`), `H100_OUT` (`~/h100out`), `AMREX_HOME` (`~/src/amrex`), `J` (build parallelism; default the allocation's cores).

## What runs

The bundle (`h100_bundle.tgz`, made on peart by `pack_peart.sh` and copied to Olivia by hand) holds the two jet checkpoints (`chk_o2` = j100/o2 step 410, `chk_o4` = j100/o4 step 150), the deck, the PRTab tables, and peart's plotfiles of the default code after 10 steps (`ref_o2`, `ref_o4`; L2 binary a7e16af0, the same code as the default here).

- **build.sbatch** (accel, 4 h, 180 GB): six 3-D CUDA executables of one commit, `CUDA_ARCH=90`, a clean object directory before each, with build time and peak compile memory: `def` (default), `e0` and `e1` (`PS_EOS_NEWTON=0`, `1`), `ni` (`PS_EOS_NOINLINE=TRUE`), `tab` (`Eos_Model=PRTab`), `mti` (`PS_MT_INLINE=TRUE`, about 62 GB for one file). Register and stack use of `def` and `ni` (cuobjdump); `fcompare` for aarch64.
- **time.sbatch** (accel, 2 h): the 10-step jet restarts used on peart, at orders 2 and 4, each configuration twice, alternating: `def`, `e0`, `e1`, `tab`, `ni`, `def` with `amrex.max_gpu_streams=4`, `def` with `PSAMR.ps_wp_edge_eos=1` (order 4); 50-step runs with regrid interval 2 or 4 and `max_grid_size` 64 or 128 (as peart's deck test); and `def` against `mti` at `PSAMR.ps_relax_mode=2` (order 2), the only mode that calls the out-of-line mass-transfer functions. Every variant's plotfile is compared with `def`'s, and `def`'s with peart's.
- **prof.sbatch** (accel, 2 h): nsys of `def` for 3 steps at each order (steady step, idle share, kernel groups, top kernels, launch and synchronisation calls), and ncu `--set full` on the relaxation kernels (orders 2 and 4) and `PS_umeth` (order 4), with the metrics of peart's 25 Dec capture.

## Predictions (written 30 Dec 2026, before any run)

Falsifiers in brackets. Decisions stay with Marc.

1. The default runs 3.5 to 5 times faster per step than on peart at both orders (October: 4.1 to 4.7). [below 2.5 or above 7: re-read]
2. ncu: the relaxation and `PS_umeth` kernels are not limited by the double-precision rate on the H100 (FP64 pipe under 35 % busy); dependency and local-memory stalls dominate. [FP64 pipe above 60 %: the Blackwell reading carries over]
3. Inversion: `e1` within 3 % of `def` at order 4, both well ahead of `e0` (at least 8 % slower at order 4). Single precision buys little where it is only twice the double-precision rate. [`def` faster than `e1` by more than 3 % at order 4: the default 2 stands. `e1` faster than `def` by more than 3 % at order 4 and not slower at order 2: propose default 1, which moves answers at round-off and re-records the references]
4. Table: under 3 % faster than `def` at order 4 (peart 5.0 %), possibly slower. [5 % or more]
5. `ps_wp_edge_eos=1`: 3 to 8 % faster at order 4 (peart 8.2 %). [under 2 %: option 1 loses its case]
6. Streams: 8 against 4 gains at least as much as on peart (20 % order 2, 15 % order 4). [under 10 %]
7. Boxes: `max_grid_size` 128 within 15 % of 64 at order 4 (peart 48 % slower). [over 30 % slower]
8. Mass transfer inlined (`mti`, mode 2): 2 to 8 % faster than out of line. [over 10 %: the `PS_MT_INLINE` default needs a decision for mode-2 runs]
9. `PS_EOS_NOINLINE`: 3 to 10 % slower than `def` (peart 3.7 and 6.6 %). [over 15 %]
10. Idle: steady-step GPU idle at least 10 % at order 2 (peart 5.0 %), with host stream synchronisations a visible part of the step. [under 7 %: host gaps are not the next lever on the target]

Items 2 and 10 choose the next code work on the target: stream synchronisations and launch count if idle is high, the relaxation kernel's register and latency shape (peart's H1 and H3 again) if item 2 holds.
