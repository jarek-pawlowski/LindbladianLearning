# LL adaptive — final estimator benchmark

Standalone version of the adaptive learning Experiment. 
Run: `python experiment.py --device cuda --out results`. 

## Physical model and data
Eight unknown parameters: T1_1, T1_2 (16–24 ps), Tphi_1, Tphi_2 (20–80 ps), tau_corr (50–200 ps), Jx, Jy, Jz (0.01–0.5 meV). All sampling is log-uniform. Hamiltonian H=(Jx XX+Jy YY+Jz ZZ)/4. Five Lindblad operators: lowering on each qubit, Z on each qubit, and Z1+Z2; rates 1/T1, 1/(2 Tphi), 1/tau_corr respectively. Fixed probe in config.py, 16 binary product projectors (H,V,D,R per qubit), times 5,10,20,40,80 ps. Exact matrix exponential and central finite differences in raw log coordinates.

Training and calibration mixture: half full prior, one sixth each family A/B/C, with independently sampled couplings within ±20% of centers, clipped to full prior. Dissipation ranges unchanged. Test only A/B/C, 100 devices per family and five independent measurement repetitions by default. Global design uses independent full-box prior, not the training mixture. All four strategies share the same warmup counts within each device/repetition; subsequent counts sampled separately. Oracle knows true parameters for allocation only; its empirical NN error is not a strict bound.

## Estimator
256-dimensional Transformer, six layers, eight heads. Linear mean head, clipped to normalized box at inference; training physics loss uses unclipped predictions as in supplied R1. Supervised MSE in raw log coordinates plus 10 times shot-normalized binomial NLL. Three DAgger-style rounds, each generating fresh devices with a frozen copy of current estimator, aggregating all previous rounds and training on aggregate. Default 120 epochs split into 40 per round; 65536 requested devices yields 21845 per round (65535 total), three snapshots each. Trajectory mix 20% global, 40% adaptive-basis, 40% adaptive-full (sampled per batch). Covariance calibration retained exactly as R1, including intermediate covariance fits; covariance is not used by the selector. No posterior sampling or Bayesian precision design. A-optimal objective uses cumulative Fisher plus 0.01 I, averaged trace inverse for global design, point estimate for adaptive design. Adaptive-basis fixes incremental time totals to global schedule.

## Defaults and outputs
30 pretraining epochs, 120 DAgger epochs, 5 intermediate covariance epochs, 20 final covariance epochs, 8192 calibration devices, 512 global prior draws, 40 Fisher iterations, warmups 8192/16384/32768/65536, 131072 extra shots, updates every 512 shots. Use `--warmups 32768` for a single warmup. Use fresh output directory. Full run is computationally expensive.

Outputs: args.json, training.json, mean_latest.pt, net.pt, train_r*.pt, cal_cache.pt, raw.json, summary.json, plots by family/warmup. Summary rmse/ham/diss are raw log RMSE; per_param stores mean squared log errors (not RMSE). crb is mean device CRB RMS, crb_rms is RMS across valid device CRBs; singular cases omitted. Dashed plot curves are local CRB diagnostics, not finite-shot guarantees. maha2 uses clipped mean at test, whereas covariance fitting uses unclipped mean, matching R1. Removing the random test group does not alter training. No legacy ablation switches are needed. Quick mode uses tiny data and budgets and all three DAgger rounds; it tests execution, not accuracy.
