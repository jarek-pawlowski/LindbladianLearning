"""Eight-parameter Transformer estimator."""
import torch
import torch.nn as nn

class MeasurementTransformer(nn.Module):
    def __init__(self, n_settings=80, d_model=256, nhead=8,
                 nlayers=6, dim_ff=512, dropout=0.05):
        super().__init__()
        self.value_embed = nn.Sequential(
            nn.Linear(2, d_model), nn.SiLU(), nn.Linear(d_model, d_model)
        )
        self.setting_embed = nn.Embedding(n_settings, d_model)
        layer = nn.TransformerEncoderLayer(
            d_model=d_model, nhead=nhead, dim_feedforward=dim_ff,
            dropout=dropout, batch_first=True, norm_first=True,
            activation="gelu",
        )
        self.encoder = nn.TransformerEncoder(
            layer, nlayers, enable_nested_tensor=False
        )
        self.head = nn.Sequential(
            nn.LayerNorm(d_model),
            nn.Linear(d_model, d_model),
            nn.SiLU(),
            nn.Linear(d_model, 8),
            nn.Identity(),
        )

    def forward(self, x):
        setting_ids = torch.arange(x.shape[1], device=x.device)
        h = self.value_embed(x) + self.setting_embed(setting_ids)[None]
        return self.head(self.encoder(h).mean(dim=1))

class Net(MeasurementTransformer):
    def __init__(self, p_mean, p_std):
        super().__init__(n_settings=80)
        self.register_buffer('p_mean',p_mean.float())
        self.register_buffer('p_std',p_std.float().clamp_min(1e-6))
        self.register_buffer('idx',torch.tril_indices(8,8))
        self.budget_embed = nn.Sequential(
            nn.Linear(1, 256),
            nn.SiLU(),
            nn.Linear(256, 256),
        )
        self.cov = nn.Sequential(
            nn.LayerNorm(257),
            nn.Linear(257, 256),
            nn.SiLU(),
            nn.Linear(256, 36),
        )
    def encode(self,n,N):
        N=N.float(); n=n.float(); K=N.sum(-1,keepdim=True)
        pz=torch.where(N>0,(n/N.clamp_min(1)-self.p_mean)/self.p_std,0.)
        x=torch.stack([pz,N/K.clamp_min(1)],-1)
        ids=torch.arange(80,device=x.device)
        return self.encoder(self.value_embed(x)+self.setting_embed(ids)[None]).mean(1)+self.budget_embed((K.clamp_min(1).log2()-12)/5)
    def forward(self,n,N):
        h=self.encode(n,N); mu=self.head(h)
        v=self.cov(torch.cat([h, N.sum(-1,keepdim=True).float().log()/12],-1))
        L=v.new_zeros(len(v),8,8); L[:,self.idx[0],self.idx[1]]=v
        d=L.diagonal(dim1=-2,dim2=-1)
        L=L-torch.diag_embed(d)+torch.diag_embed(nn.functional.softplus(d)+.001)
        return mu,L


