"""
Set edge (boundary-node) Ti and Te to a single hardcoded value each, DC harmonic, value-slot only.
2T variant of w7a_sbc_localT_dT_183/set_T_at_edge.py, species-asymmetric on purpose: Te = 2 Ti at the wall,
so a Ti/Te mix-up in the sheath BC rows changes the result.
"""
import h5py, shutil, os
from pathlib import Path

base_dir = Path(os.environ.get("DATA_DIR", "."))
IN  = base_dir / "jorek000001.h5"
OUT = base_dir / "jorek_restart.h5"

TI_EDGE    = 0.4e-3    # hardcoded target edge Ti (Ti != Te on purpose; Ti + Te = 1.2e-3)
TE_EDGE    = 0.8e-3    # hardcoded target edge Te (= 2 Ti)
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
