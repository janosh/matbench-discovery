# GXTNet

GXTNet is a graph-transformer interatomic potential developed at LG AI Research (GINE message passing + sparse
attention with a virtual node, conservative forces and stress, ZBL short-range repulsion). Details are in the paper:
<https://openreview.net/forum?id=a7V0RFClGu>

| model | training sets | parameters |
| --- | --- | --- |
| `gxtnet-s-oam` | OMat24 → MPtrj + sAlex | 7,217,665 |

Model code and weights are not released; this is a predictions-only submission produced with the shared Matbench
Discovery runners. Run settings and cost are in `gxtnet-s-oam.yml`; the artifacts are archived on Figshare (CC BY 4.0).
