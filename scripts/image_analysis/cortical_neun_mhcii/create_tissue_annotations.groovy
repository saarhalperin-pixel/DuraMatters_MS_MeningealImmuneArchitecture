/*
 * Copyright (c) 2026 The Dura Matters authors
 * SPDX-License-Identifier: CC-BY-4.0
 *
 * This file is part of the Dura Matters reproducibility package.
 * If you reuse or adapt it, cite the associated Dura Matters manuscript,
 * identify the reused material, and indicate whether changes were made.
 *
 * This software is provided "as is", without warranties or conditions of any
 * kind. It is intended for research and reproducibility, not clinical or
 * diagnostic use. Users are responsible for validating the code for their
 * intended application.
 * See the package-level LICENSE and README.md for full licensing and
 * attribution information.
 */

/*
Optional QuPath helper for creating broad cortical tissue annotations.

Install `cortical_tissue_detection.json` as a QuPath pixel classifier with the
name `cortical_tissue_detection`. Review the generated annotations and assign
the study GM/WM PathClasses manually before cell detection.
*/

setImageType('FLUORESCENCE')
selectAnnotations()
addPixelClassifierMeasurements('cortical_tissue_detection', 'cortical_tissue_detection')
createAnnotationsFromPixelClassifier(
    'cortical_tissue_detection',
    100000.0d,
    5000.0d,
    'SELECT_NEW'
)
