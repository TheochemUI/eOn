RgpotAdapter forwards rgpot's analytic Hessian-vector products, which rgpot
3.7.0 has for Morse, as eOn mass-weighted Hessian-vector products. The
instanton and line-integral tunnelling jobs build their bead and image Hessians
from them when a potential has them, instead of from finite differences.
Potentials without them, LJ and CuH2 among them until rgpot ships
OmniPotentRPC/rgpot#258 in a release, keep the finite-difference Hessians.
