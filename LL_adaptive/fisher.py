"""A-optimal shot allocation in raw log coordinates."""
import torch


def counts(w, k):
    x = w * k; n = x.floor(); r = (k - n.sum(-1)).long()
    order = (x - n).argsort(-1, descending=True)
    add = (torch.arange(w.shape[-1], device=w.device) < r[..., None]).to(w.dtype)
    return n.scatter_add(-1, order, add)


@torch.no_grad()
def design(F, N, k, iters, mode='full', ref=None):
    B, R = F.shape[:2]
    eye = torch.eye(8, device=F.device, dtype=F.dtype)
    base = torch.einsum('bs,brsij->brij', N, F) + .01 * eye
    w = F.new_full((B, 5, 16), 1 / 80)
    if ref is not None:
        r = ref.reshape(B, 5, 16); mass = r.sum(-1) / k
        if mode == 'basis': w = mass[..., None].expand_as(w) / 16
    for _ in range(iters):
        V = torch.linalg.inv(base + k * torch.einsum('bs,brsij->brij', w.reshape(B, 80), F))
        g = torch.einsum('brij,brsji->brs', V @ V, F).mean(1).reshape(B, 5, 16).clamp_min(1e-30)
        if mode == 'basis':
            u = w * g.sqrt(); w = u / u.sum(-1, keepdim=True).clamp_min(1e-300) * mass[..., None]
        else:
            w = w * g.sqrt(); w = w / w.sum((1, 2), keepdim=True)
    if mode == 'basis':
        raw = w * k; floor = raw.floor(); rem = (r.sum(-1) - floor.sum(-1)).long()
        order = (raw - floor).argsort(-1, descending=True)
        add = floor.scatter_add(-1, order, (torch.arange(16, device=F.device) < rem[..., None]).to(F.dtype)).reshape(B, 80)
    else:
        add = counts(w.reshape(B, 80), k)
    assert (add.sum(-1) == k).all() and (add >= 0).all()
    return add
