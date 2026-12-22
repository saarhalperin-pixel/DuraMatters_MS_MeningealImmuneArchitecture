# Cortical NeuN and MHC-II quantification

The cell-detection script operates on reviewed cortical annotations and runs
independent positive-cell detection for:

- MHC-II: Cy3, 0.345 µm requested resolution, sigma 1.5 µm, area 40–1000 µm²,
  threshold 90, cell expansion 4 µm;
- NeuN: Cy5, 0.345 µm requested resolution, sigma 1.5 µm, area 30–1000 µm²,
  threshold 50, cell expansion 4 µm.

The optional tissue-classifier JSON uses FITC, Gaussian sigma 4 and threshold
40 at approximately 5.52 µm/pixel. It is a broad tissue-annotation aid, not a
replacement for anatomical GM/WM review.
