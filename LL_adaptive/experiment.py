"""Final ABC benchmark: R1 estimator and point-estimate A-optimal design."""
import argparse, json, math, copy
from collections import defaultdict
from pathlib import Path
import numpy as np
import torch
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fisher import design
from physics import Physical
from model import Net
from config import CENTERS


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--pre-epochs', type=int, default=30); p.add_argument('--device', default='cuda')
    p.add_argument('--out', default='results'); p.add_argument('--quick', action='store_true')
    for k, v in dict(train=65536, cal=8192, epochs=120, cov_epochs=20, round_cov_epochs=5, batch=64,
                     phys_batch=16, prior=512, iters=40, step=512, extra=131072, test=100, repeats=5,
                     seed=1234, save_every=4, dagger=3).items():
        p.add_argument('--' + k.replace('_', '-'), type=int, default=v)
    p.add_argument('--warmups', default='8192,16384,32768,65536')
    p.add_argument('--lr', type=float, default=1e-4); p.add_argument('--lambda-phys', type=float, default=10.)
    p.add_argument('--mix', default='0.2,0.4,0.4', help='global,adaptive-basis,adaptive-full')
    p.add_argument('--train-only', action='store_true')
    a = p.parse_args()
    if a.quick:
        a.pre_epochs = 1; a.train = 8; a.cal = 8; a.epochs = 2; a.cov_epochs = 1; a.round_cov_epochs = 1
        a.batch = 4; a.phys_batch = 2; a.prior = 8; a.iters = 2; a.step = 128; a.extra = 256; a.test = 2
        a.repeats = 2; a.warmups = '256,512'; a.save_every = 1; a.dagger = 3; a.train = 12; a.epochs = 3
    mix = np.array(list(map(float, a.mix.split(','))))
    if len(mix) != 3 or not np.isfinite(mix).all() or (mix < 0).any() or mix.sum() <= 0:
        p.error('mix must contain three nonnegative weights with positive sum')
    mix /= mix.sum()
    if min(a.train, a.cal, a.batch, a.phys_batch, a.prior, a.iters, a.step, a.extra, a.test, a.repeats, a.save_every, a.dagger) <= 0:
        p.error('sample sizes, shot budgets and iteration counts must be positive')
    torch.manual_seed(a.seed); torch.set_num_threads(4); rng = np.random.default_rng(a.seed)
    dev = torch.device(a.device); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    ph = Physical(dev); mid = (ph.lo + ph.hi) / 2; half = (ph.hi - ph.lo) / 2
    halff = half.float()
    warms = list(map(int, a.warmups.split(',')))
    if not warms or min(warms) <= 0:
        p.error('warmups must be positive')
    centers = {k: torch.tensor(v, device=dev, dtype=torch.float64).log() for k, v in CENTERS.items()}

    def sample(n, region=None):
        lo = ph.lo.clone(); hi = ph.hi.clone()
        if region in centers:
            lo[5:] = torch.maximum(lo[5:], centers[region] + math.log(.8))
            hi[5:] = torch.minimum(hi[5:], centers[region] + math.log(1.2))
        return lo + (hi - lo) * torch.rand(n, 8, device=dev, dtype=lo.dtype)

    def dataset(n):
        q = n // 6; x = torch.cat([sample(n - 3 * q)] + [sample(q, r) for r in CENTERS])
        return x[torch.randperm(n, device=dev)]

    with torch.no_grad():
        pp = ph.p(dataset(min(a.train, 4096)))
    student = Net(pp.mean(0).float().cpu(), pp.std(0, unbiased=False).float().clamp_min(1e-6).cpu()).to(dev)

    def predict(policy, n, N):
        mu, L = policy(n, N)
        return mu.clamp(-1, 1), L          # posterior mean of a box prior lies inside the box
    gen = torch.Generator(device=dev).manual_seed(a.seed + 100)
    _, Fp = ph.pf(ph.lo + (ph.hi - ph.lo) * torch.rand(a.prior, 8, device=dev, dtype=ph.lo.dtype, generator=gen))
    zero = Fp.new_zeros(1, 80)
    schedules = {}
    for w in warms:   # global (prior-averaged) design, unchanged from 7.8
        G = design(Fp[None], zero, w, a.iters); N = G.clone(); steps = []
        for done in range(w, w + a.extra, a.step):
            k = min(a.step, w + a.extra - done); g = design(Fp[None], N, k, a.iters); steps.append((k, g)); N += g
        schedules[w] = (G, steps)

    @torch.no_grad()
    def plan(policy, n, N, k, typ, ref):
        """Plug-in Fisher design at the clipped mean estimate (R1)."""
        mu, _ = predict(policy, n, N)
        _, F = ph.pf(mid + half * mu.double())
        return design(F[:, None], N, k, a.iters, typ, ref if typ == 'basis' else None)

    @torch.no_grad()
    def rollout(X, P, w, mode, policy, n0=None, FT=None):
        G, steps = schedules[w]; N = G.expand(len(X), -1).clone()
        n = torch.binomial(N, P) if n0 is None else n0.clone(); yield n.clone(), N.clone()
        for i, (k, g) in enumerate(steps, 1):
            ref = g.expand(len(X), -1); typ = mode.split('-')[-1]
            if mode == 'global':
                add = ref
            elif mode == 'oracle-full':
                add = design(FT[:, None], N, k, a.iters)
            else:
                add = plan(policy, n, N, k, typ, ref)
            N += add; n += torch.binomial(add, P)
            if i % a.save_every == 0 or i == len(steps): yield n.clone(), N.clone()

    @torch.no_grad()
    def generate(n, policy, filename):
        X = dataset(n); parts = []; policy.eval()
        for i, xx in enumerate(X.split(a.batch)):
            P = ph.p(xx); w = int(rng.choice(warms))
            mode = str(rng.choice(['global', 'adaptive-basis', 'adaptive-full'], p=mix))
            snaps = list(rollout(xx, P, w, mode, policy))
            for j in [0, int(rng.integers(1, len(snaps) - 1)) if len(snaps) > 2 else len(snaps) - 1, len(snaps) - 1]:
                nn_, NN_ = snaps[j]; parts.append((xx.cpu(), nn_.cpu(), NN_.cpu()))
            if i % 25 == 0: print(filename, i, flush=True)
        data = tuple(torch.cat(v) for v in zip(*parts)); torch.save(data, out / filename); return data

    def batches(data):
        for ix in torch.randperm(len(data[0])).split(a.batch): yield tuple(v[ix].to(dev) for v in data)

    @torch.no_grad()
    def predata():
        parts = []
        for X in dataset(a.train).split(a.batch):
            P = ph.p(X); w = int(rng.choice(warms)); G, steps = schedules[w]
            j = int(rng.integers(0, len(steps) + 1)); N = G.clone()
            for _, g in steps[:j]: N += g
            if rng.random() < .5:
                N = N.expand(len(X), -1).clone()
            else:
                k = int(N.sum()); wts = torch.rand_like(P).pow(4); wts /= wts.sum(-1, keepdim=True)
                raw = wts * k; N = raw.floor(); rem = (k - N.sum(-1)).long()
                order = (raw - N).argsort(-1, descending=True)
                N.scatter_add_(-1, order, (torch.arange(80, device=dev) < rem[:, None]).to(N.dtype))
            parts.append((X.cpu(), torch.binomial(N, P).cpu(), N.cpu()))
        return tuple(torch.cat(v) for v in zip(*parts))

    history = []
    (out / 'args.json').write_text(json.dumps({**vars(a), 'design_base': 'fisher', 'post_samples': 1, 'head': 'linear', 'loss_space': 'raw'}, indent=2))

    def fit(data, epochs, stage):
        student.requires_grad_(True)
        opt = torch.optim.AdamW([v for k, v in student.named_parameters() if not k.startswith('cov.')], lr=a.lr)
        wt = halff
        for ep in range(epochs):
            student.train(); losses = []
            for X, n, N in batches(data):
                mu = student.head(student.encode(n, N)); tgt = ((X - mid) / half).float()
                mse = ((mu - tgt) * wt).square().mean()
                b = min(a.phys_batch, len(X)); pp_ = ph.p(mid + half * mu[:b].double())
                phys = -(n[:b] * pp_.log() + (N[:b] - n[:b]) * torch.log1p(-pp_)).sum() / N[:b].sum()
                loss = mse + a.lambda_phys * phys
                opt.zero_grad(); loss.backward(); torch.nn.utils.clip_grad_norm_(student.parameters(), 5); opt.step()
                losses.append([mse.item(), phys.item()])
            history.append(dict(stage=stage, epoch=ep + 1, mse=float(np.mean(losses, 0)[0]), physics=float(np.mean(losses, 0)[1])))
            print(history[-1], flush=True); (out / 'training.json').write_text(json.dumps(history))
            torch.save(student.state_dict(), out / 'mean_latest.pt')

    def fit_cov(data, epochs, stage):
        """Gaussian NLL for the covariance head with the encoder and mean head frozen."""
        student.eval(); student.requires_grad_(False); student.cov.requires_grad_(True)
        co = torch.optim.AdamW(student.cov.parameters(), lr=3e-4)
        for ep in range(epochs):
            ls = []
            for X, n, N in batches(data):
                mu, L = student(n, N); e = ((X - mid) / half).float() - mu.detach()
                r = torch.linalg.solve_triangular(L, e[..., None], upper=False)
                loss = (.5 * r.square().sum((1, 2)) + L.diagonal(dim1=-2, dim2=-1).log().sum(-1)).mean()
                co.zero_grad(); loss.backward(); co.step(); ls.append(loss.item())
            history.append(dict(stage=stage, epoch=ep + 1, cov_nll=float(np.mean(ls)))); print(history[-1], flush=True)
        student.requires_grad_(True)

    def snapshot_policy():
        return copy.deepcopy(student).eval().requires_grad_(False)

    pre = predata()
    fit(pre, a.pre_epochs, 'pretrain'); fit_cov(pre, a.round_cov_epochs, 'cov-pretrain'); del pre
    # DAgger: each round generates trajectories with the current student as teacher
    # and trains on the aggregate, so test-time allocations are in-distribution.
    agg = None; per_round = max(a.train // a.dagger, a.batch); ep_round = max(a.epochs // a.dagger, 1)
    for rd in range(a.dagger):
        new = generate(per_round, snapshot_policy(), f'train_r{rd}.pt')
        agg = new if agg is None else tuple(torch.cat(v) for v in zip(agg, new))
        fit(agg, ep_round, f'dagger{rd}'); fit_cov(agg, a.round_cov_epochs, f'cov-dagger{rd}')
    del agg
    cal = generate(a.cal, snapshot_policy(), 'cal_cache.pt')
    if a.cov_epochs: fit_cov(cal, a.cov_epochs, 'cov-final')
    (out / 'training.json').write_text(json.dumps(history, indent=2))
    torch.save(student.state_dict(), out / 'net.pt')
    if a.train_only: return

    student.eval(); records = []; torch.manual_seed(a.seed + 10000)
    with torch.no_grad():
        for region in CENTERS:
            X = sample(a.test, region).repeat_interleave(a.repeats, 0)
            for w in warms:
                for start in range(0, len(X), a.batch):
                    xx = X[start:start + a.batch]; P, FT = ph.pf(xx); G, _ = schedules[w]
                    n0 = torch.binomial(G.expand(len(xx), -1), P)
                    for mode in ['global', 'adaptive-basis', 'adaptive-full', 'oracle-full']:
                        for n, N in rollout(xx, P, w, mode, student, n0, FT):
                            K = int(N[0].sum()); F = torch.einsum('bs,bsij->bij', N, FT); ev = torch.linalg.eigvalsh(F)
                            crb = torch.where(ev[:, 0] > 1e-12, ev.clamp_min(1e-12).reciprocal().mean(-1).sqrt(), torch.nan)
                            mu, L = predict(student, n, N); e = (mid + half * mu.double() - xx).square()
                            # Calibration: squared Mahalanobis error, should average ~8 if the covariance is honest.
                            r = torch.linalg.solve_triangular(L.double(), ((xx - mid) / half - mu.double())[..., None], upper=False)
                            m2 = r.square().sum((1, 2))
                            for j in range(len(xx)):
                                records.append(dict(region=region, warm=w, K=K, mode=mode, index=start + j,
                                                    log_sq=e[j].tolist(), maha2=float(m2[j]),
                                                    crb=float(crb[j]) if torch.isfinite(crb[j]) else None))
                print('benchmark', region, w, flush=True)
    (out / 'raw.json').write_text(json.dumps(records))
    groups = defaultdict(list); keys = ['region', 'warm', 'K', 'mode']
    for r in records: groups[tuple(r[k] for k in keys)].append(r)
    summary = []
    for key, rs in sorted(groups.items(), key=lambda kv: tuple(map(str, kv[0]))):
        e = np.array([r['log_sq'] for r in rs]); c = np.array([r['crb'] for r in rs if r['crb'] is not None])
        summary.append(dict(zip(keys, key), rmse=float(e.mean() ** .5), ham=float(e[:, 5:].mean() ** .5),
                            diss=float(e[:, :5].mean() ** .5), per_param=e.mean(0).tolist(),
                            crb=float(c.mean()) if len(c) else None,
                            crb_rms=float((c ** 2).mean() ** .5) if len(c) else None,
                            maha2=float(np.mean([r['maha2'] for r in rs]))))
    (out / 'training.json').write_text(json.dumps(history, indent=2))
    (out / 'summary.json').write_text(json.dumps(dict(args=json.loads((out / 'args.json').read_text()), rows=summary), indent=2))
    for region in CENTERS:
        for w in warms:
            fig, ax = plt.subplots()
            for mode in ['global', 'adaptive-basis', 'adaptive-full', 'oracle-full']:
                rr = sorted([r for r in summary if (r['region'], r['warm'], r['mode']) == (region, w, mode)], key=lambda r: r['K'])
                l, = ax.plot([r['K'] for r in rr], [r['rmse'] for r in rr], label=mode)
                ax.plot([r['K'] for r in rr], [r['crb_rms'] for r in rr], ls='--', lw=.8, color=l.get_color())
            ax.set(xlabel='Shots', ylabel='RMSE of ln theta (dashed: CRB)'); ax.legend(fontsize=6)
            fig.tight_layout(); fig.savefig(out / f'{region}_{w}.png', dpi=180); plt.close(fig)


if __name__ == '__main__':
    main()
