"""
Set edge (boundary-node) Ti and Te to a single hardcoded value each, DC harmonic, value-slot only.
2T twin of w7a_sbc_dirichletT_183/set_T_at_edge.py: Ti = Te = T_EDGE_1T/2, so Ti + Te equals the 1T edge T.
"""
import h5py, shutil, os
from pathlib import Path

base_dir = Path(os.environ.get("DATA_DIR", "."))
IN  = base_dir / "jorek000001.h5"
OUT = base_dir / "jorek_restart.h5"

TI_EDGE    = 0.5e-3    # hardcoded target edge Ti (Ti + Te = 1e-3 = edge T of the 1T test)
TE_EDGE    = 0.5e-3    # hardcoded target edge Te
N_VAR      = 8         # model 183 with with_vpar and with_TiTe: Psi Phi zj w rho Ti Vpar Te
VAR_TI_F90 = 6         # 1-based, models/model183/mod_model_settings.f90 (var_Ti)
VAR_TE_F90 = 8         # 1-based, n_var_base + n_var_vpar + 1 (var_Te)

shutil.copy(IN, OUT)
with h5py.File(OUT, "r+") as f:
    v = f["values"][:]                       # (n_var, n_degrees, n_tor, n_nodes)
    b = f["boundary"][:].ravel()              # (n_nodes,)
    assert v.shape[0] == int(f["n_var"][()].ravel()[0])   # n_var is stored as a 1-element array
    assert v.shape[0] == N_VAR, "expected a with_vpar + with_TiTe restart (n_var = 8)"
    assert v.shape[-1] == b.shape[0]
    v[VAR_TI_F90 - 1, 0, 0, b != 0] = TI_EDGE   # (var, degree=value, tor=DC, node)
    v[VAR_TE_F90 - 1, 0, 0, b != 0] = TE_EDGE
    f["values"][...] = v
    print(f"\n\nMANUALLY set Ti={TI_EDGE:.3e}, Te={TE_EDGE:.3e} at {(b!=0).sum()} boundary nodes-> {OUT}\n\n")
