from pathlib import Path
import json
import pandas as pd
import numpy as np
import palantir

out = Path('trajectory_reconstruction')
ms = pd.read_csv(out / 'diffusion_multiscale.csv', index_col=0)
md = pd.read_csv(out / 'metadata_originali.csv', index_col=0).loc[ms.index]
hp1 = md['lineage_subclusters'].str.contains('SOX2', na=False)
root = ms.loc[hp1].iloc[:, 0].idxmin()
(out / 'seed_palantir.txt').write_text(root + '\n')
(out / 'parametri_palantir.json').write_text(json.dumps({
    'root_barcode': root, 'selection': 'HP-1 with minimum first multiscale coordinate; user requested',
    'num_waypoints': 500, 'n_jobs': 1, 'seed': 20,
    'use_early_cell_as_start': True, 'terminal_states': 'automatic',
    'palantir_version': palantir.__version__}, indent=2))
print('Root:', root, flush=True)
# Stessi 500 waypoints di SeuratExtend. La root richiesta viene usata esattamente.
pr = palantir.core.run_palantir(ms, root, num_waypoints=500, n_jobs=1,
                              use_early_cell_as_start=True, seed=20)
result = pd.concat([pr.pseudotime.rename('Pseudotime'),
                    pr.entropy.rename('Entropy'), pr.branch_probs], axis=1).loc[ms.index]
assert result.shape[0] == 35076 and np.isfinite(result.to_numpy()).all()
assert np.allclose(pr.branch_probs.sum(axis=1), 1, atol=1e-5)
result.to_csv(out / 'palantir_results.csv')
print(result[['Pseudotime','Entropy']].describe().to_string(), flush=True)
print('Terminal states:', list(pr.branch_probs.columns), flush=True)
