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
QuPath meningeal cell detection, classification and export

-----------------------------------------------------------------------
OVERVIEW (what this script does, in plain terms)
1) Assumes a single, manually drawn annotation ROI is present (QC step; does not need to be precise):
   - This ROI is intentionally used as a global "analysis mask".
   - This pipeline is optimized for single-marker chromogenic IHC (DAB visualization).
   - If tissue exists as multiple disconnected segments, merge them into ONE ROI.
   - The ROI is a chance to exclude folds/tears/ink and perform basic QC before segmentation.
2) Runs Cellpose2D detection inside the selected ROI (speed optimization).
3) Applies conservative nucleus-level filters to remove common artifacts.
4) Creates tissue annotations using an explicit image-to-classifier mapping.
5) Re-inserts detections into the hierarchy so cells are parented to the newly created tissue annotations.
6) Removes detections outside the detected tissue.
7) Runs an object classifier and exports detection + annotation measurements to CSV.

-----------------------------------------------------------------------
DEPENDENCIES / ASSUMPTIONS
- QuPath project context: this script expects to be run from within a QuPath project
  (it uses PROJECT_BASE_DIR, getProjectEntry(), and project export folders).
- Cellpose extension: requires the BIOP Cellpose extension (Cellpose2D).
- Pixel classifiers: requires the named classifiers in `tissue_classifier_map.csv`
  to be present in the QuPath project.
- Object classifier: expects `meningeal_dab_cell_classifier.json` to be installed
  under QuPath object classifiers.

INPUT CONTRACT
- Place `tissue_classifier_map.csv` in the QuPath project directory.
- Required columns, in this order: `source_image_name,image_id,classifier_name`.
- `source_image_name` must exactly match QuPath scanner metadata.
- `image_id` is the stable pseudonymous identifier used for public exports.
- Names are never inferred, repaired, or parsed from project conventions.

OPTIONAL (disabled) SAFETY CHECK
- If you want the script to fail fast when more than one manual annotation ROI exists, you can enable the optional
  block marked "OPTIONAL FAIL-FAST CHECK" below. It does not change the analysis logic; it only guards against
  accidental extra annotations.
*/

import qupath.lib.scripting.QP
import qupath.ext.biop.cellpose.Cellpose2D
import qupath.lib.gui.commands.Commands
import qupath.lib.gui.dialogs.Dialogs
import qupath.opencv.ops.ImageOps

// Retrieve image data and stain vectors
def imageData = getCurrentImageData()
var stains = imageData.getColorDeconvolutionStains()
def expectedPixelSizeUm = 0.2736
def pixelSizeToleranceUm = 0.0001
def pixelSizeUm = getCurrentServer().getPixelCalibration().getAveragedPixelSize()
if (!Double.isFinite(pixelSizeUm) || pixelSizeUm <= 0) {
    Dialogs.showErrorMessage("Pixel Calibration Error", "A valid pixel size could not be read from the scanner metadata.")
    return
}
if (Math.abs(pixelSizeUm - expectedPixelSizeUm) > pixelSizeToleranceUm) {
    Dialogs.showErrorMessage(
        "Pixel Calibration Error",
        "Expected ${expectedPixelSizeUm} µm/pixel from the validated scanner metadata, but found ${pixelSizeUm} µm/pixel. Processing stopped."
    )
    return
}
println "Validated scanner-metadata pixel size: ${pixelSizeUm} µm/pixel (expected ${expectedPixelSizeUm} µm/pixel)"

// ---------------------------------------------------------------------
// Step 0) Ensure a single parent annotation ROI exists (manual QC mask)
// ---------------------------------------------------------------------
// Create full-image annotation if no annotation exists.
// In the executed workflow, the annotation ROI was usually drawn by hand.
// If tissue exists in multiple disconnected segments, it should be merged into ONE ROI.

def t = getAnnotationObjects()
if (t.size() == 0) {
    println "No annotation exists. Creating full image annotation ..."
    createFullImageAnnotation(true)
}

// OPTIONAL FAIL-FAST CHECK (DISABLED)
// Uncomment to enforce exactly one manual annotation ROI.
// def ann = getAnnotationObjects()
// if (ann.size() != 1) {
//     throw new IllegalStateException("Expected exactly 1 manual ROI annotation, found " + ann.size())
// }

// Select annotations for cell detection
selectAnnotations()

// ---------------------------------------------------------------------
// Step 1) (Optional) temporary low-res tissue annotation
// ---------------------------------------------------------------------
// Optional helper for faster resolveHierarchy() execution on large images.
//createAnnotationsFromPixelClassifier("first_step_test", 5000.0, 100.0, "SELECT_NEW")
//addPixelClassifierMeasurements("first_step_test", "first_step_test")

// ---------------------------------------------------------------------
// Step 2) Cellpose detection (run only inside the selected ROI). Adjust parameters to your project needs.
// ---------------------------------------------------------------------

def pathModel = 'Cyto3'
def cellpose = Cellpose2D.builder(pathModel)
        .pixelSize(pixelSizeUm)
        .preprocess(
            ImageOps.Channels.deconvolve(stains), // Color deconvolution
            ImageOps.Channels.extract(0,1),       // Extract the first stain and then DAB
            ImageOps.Filters.median(2)            // Apply a small median filter
        )
        .tileSize(3072)
        .cellprobThreshold(0.18)
        .flowThreshold(0.68)
        .diameter(22)
        .addParameter("anisotropy", "8")
        .cellExpansion(2.6)
        .measureShape()
        .measureIntensity()
        .build()

def pathObjects = getSelectedObjects()
if (pathObjects.isEmpty()) {
    Dialogs.showErrorMessage("Cellpose", "Please select a parent object!")
    return
}
cellpose.detectObjects(imageData, pathObjects)
println "Cellpose detection script done"

// ---------------------------------------------------------------------
// Step 3) Detection-level artifact filters
// ---------------------------------------------------------------------
// All filters are applied, then resolveHierarchy() is called once later.

// -------------------------------
// Filters for Object Removal (all filters applied, then resolveHierarchy() called once). This is a master-level cleanup step to exclude biologically implausible detections. Adjust parameters as needed.
// -------------------------------
def applyFilters() {
    def minTotalNucleusArea = 10    // Minimum nucleus area in µm²
    def maxTotalNucleusArea = 165   // Maximum nucleus area in µm²
    def maxHematoxylinMean = 0.5    // Maximum Hematoxylin intensity for artifact removal
    def maxHematoxylinSD = 0.35     // Maximum Hematoxylin Std.Dev for outlier removal
    def minNucleusLength = 15.5     // Minimum nucleus length (µm) to be considered valid
    def minHematoxylinMean = 0.042  // Minimum Hematoxylin Mean Intensity to keep

    // Remove nuclei with area outside the valid range
    def invalidNuclei = getDetectionObjects().findAll {
        def nucleusArea = it.getMeasurementList().getMeasurementValue("Nucleus: Area µm^2")
        return nucleusArea != null && !Double.isNaN(nucleusArea) &&
               (nucleusArea < minTotalNucleusArea || nucleusArea > maxTotalNucleusArea)
    }
    removeObjects(invalidNuclei, true)
    println "Removed nuclei with area < ${minTotalNucleusArea} µm² or > ${maxTotalNucleusArea} µm²"

    // Remove nuclei with a length below the minimum threshold
    def smallNucleiObjects = getDetectionObjects().findAll {
        def nucleusLength = it.getMeasurementList().getMeasurementValue("Nucleus: Length µm")
        return nucleusLength != null && !Double.isNaN(nucleusLength) && nucleusLength < minNucleusLength
    }
    removeObjects(smallNucleiObjects, true)
    println "Removed nuclei with Length < ${minNucleusLength} µm"

    // Remove overstained/high variability artifacts
    def darkArtifacts = getDetectionObjects().findAll {
        def meanIntensity = it.getMeasurementList().getMeasurementValue("Hematoxylin: Nucleus: Mean")
        def stdDev = it.getMeasurementList().getMeasurementValue("Hematoxylin: Nucleus Std.Dev")
        return meanIntensity != null && stdDev != null &&
               (meanIntensity > maxHematoxylinMean && stdDev > maxHematoxylinSD)
    }
    removeObjects(darkArtifacts, true)
    println "Removed artifacts with Hematoxylin Mean > ${maxHematoxylinMean} and Std.Dev > ${maxHematoxylinSD}"

    // Remove objects with low Hematoxylin mean intensity
    def lowMeanObjects = getDetectionObjects().findAll {
        def meanIntensity = it.getMeasurementList().getMeasurementValue("Hematoxylin: Nucleus: Mean")
        return meanIntensity != null && !Double.isNaN(meanIntensity) &&
               meanIntensity < minHematoxylinMean
    }
    removeObjects(lowMeanObjects, true)
    println "Removed objects with Hematoxylin: Nucleus Mean < ${minHematoxylinMean}"
}

applyFilters()

// ---------------------------------------------------------------------
// Step 4) Tissue annotation (pixel classifier), using per-image mapping
// ---------------------------------------------------------------------
// **** Tissue Annotation Section ****
// Expected CSV header: source_image_name,image_id,classifier_name
def mappingFile = new File(buildFilePath(PROJECT_BASE_DIR, 'tissue_classifier_map.csv'))
def classifierMap = [:]

if (!mappingFile.exists()) {
    Dialogs.showErrorMessage("Mapping File Error", "Mapping file not found: " + mappingFile.getAbsolutePath())
    return
}

// Read and validate the mapping file.
mappingFile.eachLine { line, lineNumber ->
    if (lineNumber == 1) {
        if (line.trim() != 'source_image_name,image_id,classifier_name') {
            throw new IllegalArgumentException(
                'tissue_classifier_map.csv must have header: source_image_name,image_id,classifier_name'
            )
        }
        return
    }
    if (line.trim().isEmpty()) return
    def tokens = line.split(',', -1)
    if (tokens.size() != 3 || tokens.any { it.trim().isEmpty() }) {
        throw new IllegalArgumentException(
            "Invalid tissue_classifier_map.csv row ${lineNumber}; expected three non-empty values."
        )
    }
    def sourceImageName = tokens[0].trim()
    if (classifierMap.containsKey(sourceImageName)) {
        throw new IllegalArgumentException(
            "Duplicate source_image_name in tissue_classifier_map.csv: ${sourceImageName}"
        )
    }
    classifierMap[sourceImageName] = [
        imageId: tokens[1].trim(),
        classifierName: tokens[2].trim()
    ]
}

// Retrieve current image data and name
def sourceImageName = imageData.getServer().getMetadata().getName()
println "Current source image: " + sourceImageName

if (classifierMap.containsKey(sourceImageName)) {
    def imageConfig = classifierMap[sourceImageName]
    def tissueClassifier = imageConfig.classifierName
    println "Applying tissue classifier: " + tissueClassifier
    // Remove the first low-resolution tissue detection
    //def firstTissue = getAnnotationObjects().findAll{it.getPathClass() == getPathClass("tissue")}
    //removeObjects(firstTissue, true)
    selectAnnotations()
    // Apply tissue annotation using the specified pixel classifier and parameters.
    createAnnotationsFromPixelClassifier(tissueClassifier, 5000.0, 100.0, "SELECT_NEW")
    addPixelClassifierMeasurements(tissueClassifier, tissueClassifier)
} else {
    Dialogs.showErrorMessage(
        "Mapping Error",
        "No tissue classifier mapping found for the current image. Processing stopped."
    )
    return
}

// **** End Tissue Annotation Section ****

// ---------------------------------------------------------------------
// Step 5) Hierarchy reassignment and outside-tissue cleanup
// ---------------------------------------------------------------------
// Fix hierarchy: put the cells into the newly detected tissue.

selectCells() // QuPath version compatibility: selectDetections() may be required.
Commands.insertSelectedObjectsInHierarchy(getCurrentImageData())

// Now remove the cells outside of the detected tissue
// NOTE: This assumes exactly one non-tissue parent annotation exists (the manual QC ROI).
def parentAnno = getAnnotationObjects().findAll{it.getPathClass() != getPathClass("tissue")}[0]
def toRemove = getDetectionObjects().findAll{it.getParent() == parentAnno}
removeObjects(toRemove, true)

// ---------------------------------------------------------------------
// Step 6) Object classification (DAB) and exports
// ---------------------------------------------------------------------
runObjectClassifier("meningeal_dab_cell_classifier");

println('Cells have been classified, now save...')

// Export under the stable pseudonymous image_id from the mapping file.
def publicImageId = classifierMap[sourceImageName].imageId
def name = publicImageId + '.csv'
def path = buildFilePath(PROJECT_BASE_DIR, 'exports', 'detections')
mkdirs(path)
path = buildFilePath(path, name)
saveDetectionMeasurements(path)

def name2 = publicImageId + '.csv'
def path2 = buildFilePath(PROJECT_BASE_DIR, 'exports', 'annotations')
mkdirs(path2)
path2 = buildFilePath(path2, name2)
saveAnnotationMeasurements(path2)

print "Saving complete; script finished."
