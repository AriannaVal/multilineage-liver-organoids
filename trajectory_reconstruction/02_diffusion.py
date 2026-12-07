"""Stesse chiamate Palantir del wrapper SeuratExtend::Palantir.RunDM.
Da eseguire dalla cartella Paper; non sceglie la cellula iniziale.
"""
from pathlib import Path
import importlib.metadata
import numpy as np
import pandas as pd
import palantir

out = Path('trajectory_reconstruction')
np.random.seed(42)
pca = pd.read_csv(out / 'pca.csv', index_col=0)
dm = palantir.utils.run_diffusion_maps(pca, n_components=50)
ms = palantir.utils.determine_multiscale_space(dm)
dm['EigenVectors'].to_csv(out / 'diffusion_eigenvectors.csv')
ms.to_csv(out / 'diffusion_multiscale.csv')
(out / 'palantir_version.txt').write_text(importlib.metadata.version('palantir'))
