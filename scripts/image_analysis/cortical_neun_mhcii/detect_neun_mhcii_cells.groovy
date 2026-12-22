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
QuPath cortical NeuN and MHC-II quantification

Purpose
-------
Run independent positive-cell detections for MHC-II (Cy3) and NeuN (Cy5)
within the currently selected cortical annotations. The parameter values are
the executed study settings. Anatomical GM/WM and regional ROI delineation is
performed before running this script, as described in the Methods.

Input contract
--------------
Place `cortical_image_map.csv` in the QuPath project directory with columns:
source_image_name,image_id

The mapping remains project-local because source image names may contain
internal acquisition identifiers. Public outputs use only `image_id`.
*/

import qupath.lib.gui.dialogs.Dialogs

setImageType('FLUORESCENCE')

String csvValue(Object value) {
    String text = value == null ? '' : value.toString()
    if (text.contains(',') || text.contains('"') || text.contains('\n'))
        return '"' + text.replace('"', '""') + '"'
    return text
}

void prependIdentifiers(File file, String imageId, String measurementType) {
    def lines = file.readLines('UTF-8')
    if (lines.isEmpty())
        throw new IllegalStateException("Empty QuPath export: ${file}")
    file.withWriter('UTF-8') { writer ->
        writer.println('image_id,measurement_type,' + lines[0])
        lines.drop(1).each { line ->
            writer.println(csvValue(imageId) + ',' + csvValue(measurementType) + ',' + line)
        }
    }
}

def mappingFile = new File(buildFilePath(PROJECT_BASE_DIR, 'cortical_image_map.csv'))
if (!mappingFile.isFile()) {
    Dialogs.showErrorMessage('Image mapping', "Mapping file not found: ${mappingFile}")
    return
}

def lines = mappingFile.readLines('UTF-8').findAll { !it.trim().isEmpty() }
if (lines.isEmpty() || lines[0].trim() != 'source_image_name,image_id')
    throw new IllegalStateException(
        'cortical_image_map.csv must have header: source_image_name,image_id'
    )

def imageMap = [:]
lines.drop(1).eachWithIndex { line, index ->
    def fields = line.split(',', -1).collect { it.trim() }
    if (fields.size() != 2 || fields.any { it.isEmpty() })
        throw new IllegalStateException("Invalid mapping row ${index + 2}")
    if (imageMap.containsKey(fields[0]))
        throw new IllegalStateException("Duplicate source_image_name: ${fields[0]}")
    imageMap[fields[0]] = fields[1]
}

def sourceImageName = getCurrentImageData().getServer().getMetadata().getName()
def imageId = imageMap[sourceImageName]
if (imageId == null)
    throw new IllegalStateException('No public image_id is mapped to the current image.')

if (getSelectedObjects().isEmpty()) {
    Dialogs.showErrorMessage('ROI selection', 'Select the cortical GM/WM annotations before running.')
    return
}

def outputDirectory = new File(buildFilePath(PROJECT_BASE_DIR, 'exports', 'cortical_cells'))
outputDirectory.mkdirs()

def analyses = [
    [
        label: 'mhcii',
        channel: 'Cy3',
        requestedPixelSizeMicrons: 0.345d,
        sigmaMicrons: 1.5d,
        minAreaMicrons: 40.0d,
        maxAreaMicrons: 1000.0d,
        threshold: 90.0d,
        thresholdCompartment: 'Cell: Cy3 mean',
    ],
    [
        label: 'neun',
        channel: 'Cy5',
        requestedPixelSizeMicrons: 0.345d,
        sigmaMicrons: 1.5d,
        minAreaMicrons: 30.0d,
        maxAreaMicrons: 1000.0d,
        threshold: 50.0d,
        thresholdCompartment: 'Cell: Cy5 mean',
    ],
]

analyses.each { analysis ->
    clearDetections()
    selectAnnotations()
    def parameters = [
        detectionImage: analysis.channel,
        requestedPixelSizeMicrons: analysis.requestedPixelSizeMicrons,
        backgroundRadiusMicrons: 0.0d,
        backgroundByReconstruction: false,
        medianRadiusMicrons: 0.0d,
        sigmaMicrons: analysis.sigmaMicrons,
        minAreaMicrons: analysis.minAreaMicrons,
        maxAreaMicrons: analysis.maxAreaMicrons,
        threshold: analysis.threshold,
        watershedPostProcess: false,
        cellExpansionMicrons: 4.0d,
        includeNuclei: true,
        smoothBoundaries: false,
        makeMeasurements: true,
        thresholdCompartment: analysis.thresholdCompartment,
        thresholdPositive1: 0.0d,
        thresholdPositive2: 200.0d,
        thresholdPositive3: 300.0d,
        singleThreshold: true,
    ]
    runPlugin(
        'qupath.imagej.detect.cells.PositiveCellDetection',
        groovy.json.JsonOutput.toJson(parameters)
    )
    def outputFile = new File(outputDirectory, "${imageId}_${analysis.label}.csv")
    saveAnnotationMeasurements(outputFile.getAbsolutePath())
    prependIdentifiers(outputFile, imageId, analysis.label)
}

println "Cortical NeuN/MHC-II measurements exported for ${imageId}."
