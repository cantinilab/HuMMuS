# Motifs database class

MotifsDatabase object stores motifs(PFM matrices) and tf2motifs (TF to
motifs names mapping) data.

## Slots

- `motifs`:

  (TFBSTools::PWMatrixList) - PFM matrices.

- `tf2motifs`:

  (data.frame) - TF to motif names mapping. Columns: motif, tf.

- `tfs`:

  (character) - Names of the TFs in tf2motifs.
