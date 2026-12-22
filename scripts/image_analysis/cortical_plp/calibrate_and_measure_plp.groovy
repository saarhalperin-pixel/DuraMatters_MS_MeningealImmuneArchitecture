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

import com.google.gson.*

/*
Cortical PLP threshold calibration and AF-corrected area measurement

QuPath: 0.6.0

Methods reference and scope
---------------------------
The scientific rationale, ROI-selection procedure, visual quality control and
interpretation are described in the manuscript's Supplementary Note N5,
"Whole-slide quantification of cortical PLP-positive area fraction." This
script implements the computational steps; it does not automate anatomical
GM/WM delineation, selection of representative calibration ROIs, or visual
verification of threshold performance.

Threshold calibration follows:
  T = I_bg,max + alpha * (I_sig,med - I_bg,max)

Operationally, when several calibration ROIs are supplied, I_bg,max is the
median of the individual background-ROI maxima and I_sig,med is the median of
the individual signal-ROI medians. GM and WM use separate PLP thresholds with
alpha=0.33. High FITC autofluorescence uses alpha=0.66.

AF correction is performed in area space for each GM or WM ROI:
  PLP_corrected_area = max(PLP_positive_area - AF_positive_area, 0)
  PLP_corrected_percent = 100 * PLP_corrected_area / total_ROI_area

The PLP and high-AF classifiers use identical FITC preprocessing, and the AF
threshold must exceed both PLP thresholds. The script checks this condition
before quantification.

This script has two mutually exclusive modes:
  CALIBRATE  - derive one fixed GM, WM and AF threshold set for a batch,
               update the three classifier JSON files, write a calibration
               record and stop.
  QUANTIFY   - read the frozen classifier thresholds, measure PLP and AF area
               in GM/WM ROIs, subtract AF in area space, and export one
               pseudonymous CSV for the current image.

Edit RUN_MODE deliberately before execution. QUANTIFY never recalibrates.

Required project files:
  plp_image_map.csv
  classifiers/pixel_classifiers/PLP_thresh_GM.json
  classifiers/pixel_classifiers/PLP_thresh_WM.json
  classifiers/pixel_classifiers/AF_high_FITC.json

Required plp_image_map.csv header:
  source_image_name,image_id,batch_id

The mapping is intentionally excluded from the public package because
source_image_name may contain identifiable acquisition metadata.
*/

setImageType('FLUORESCENCE')

// -------------------------------------------------------------------------
// Deliberate run control
// -------------------------------------------------------------------------
final String RUN_MODE = 'QUANTIFY'  // permitted: CALIBRATE or QUANTIFY

// Calibration sampling settings used in the authoritative source script.
final double CALIBRATION_PIXEL_SIZE_UM = 2.0d
final double CALIBRATION_TILE_SIZE_UM = 50.0d
final double ALPHA_PLP = 0.33d
final double ALPHA_AF = 0.66d

// Calibration ROI PathClasses.
final String CLS_NO_TISSUE = 'no tissue'
final String CLS_GM_BACKGROUND = 'GM background'
final String CLS_GM_SIGNAL = 'GM signal'
final String CLS_WM_BACKGROUND = 'WM background'
final String CLS_WM_SIGNAL = 'WM signal'
final String CLS_AF = 'AF'

// Production tissue ROI PathClasses. Legacy spelling is retained because it
// was used in the executed QuPath project.
final String CLASS_GM = 'grey_mater'
final String CLASS_WM = 'white_mater'

final String CLASSIFIER_GM = 'PLP_thresh_GM'
final String CLASSIFIER_WM = 'PLP_thresh_WM'
final String CLASSIFIER_AF = 'AF_high_FITC'
final String PREFIX_GM = 'PLP_GM'
final String PREFIX_WM = 'PLP_WM'
final String PREFIX_AF = 'AF'

// The authoritative classifier JSONs label their positive output class PLP,
// including the high-AF classifier. This label is retained for equivalence.
final String POSITIVE_CLASS_LABEL = 'PLP'
final String IGNORE_CLASS_LABEL = 'ignore'

// -------------------------------------------------------------------------
// Generic helpers
// -------------------------------------------------------------------------
void clearDetectionsRobust() {
    try {
        clearDetections()
        return
    } catch (Throwable ignored) {}
    try {
        def detections = getDetectionObjects()
        if (detections != null && !detections.isEmpty())
            removeObjects(detections, true)
    } catch (Throwable ignored) {
        println 'WARN: Could not clear detections; continuing.'
    }
}

Double getMeasurementValue(def object, String key) {
    def list = object?.getMeasurementList()
    if (list == null || key == null) return Double.NaN
    try {
        if (list.metaClass.respondsTo(list, 'getMeasurementValue', String))
            return (double) list.getMeasurementValue(key)
    } catch (Throwable ignored) {}
    try {
        def names = list.getMeasurementNames()?.collect { it.toString() }
        int index = names == null ? -1 : names.indexOf(key)
        if (index >= 0 && list.metaClass.respondsTo(
                list, 'getMeasurementValue', Integer.TYPE))
            return (double) list.getMeasurementValue(index)
    } catch (Throwable ignored) {}
    try {
        def value = list.get(key)
        if (value instanceof Number) return ((Number) value).doubleValue()
        if (value != null) return Double.parseDouble(value.toString())
    } catch (Throwable ignored) {}
    return Double.NaN
}

List<String> measurementNames(def object) {
    try {
        return object?.getMeasurementList()?.getMeasurementNames()?.collect {
            it.toString()
        } ?: []
    } catch (Throwable ignored) {
        return []
    }
}

double medianWithoutNaN(List<Double> values) {
    def clean = values.findAll {
        it != null && !Double.isNaN(it)
    }.sort()
    if (clean.isEmpty()) return Double.NaN
    int n = clean.size()
    if (n % 2 == 1) return (double) clean[(int) (n / 2)]
    return ((double) clean[(int) (n / 2 - 1)] +
            (double) clean[(int) (n / 2)]) / 2.0d
}

double interpolateThreshold(double backgroundMaximum,
                            double signalMedian,
                            double alpha) {
    return backgroundMaximum + alpha * (signalMedian - backgroundMaximum)
}

String csvValue(def value) {
    if (value == null) return ''
    if (value instanceof Double && Double.isNaN((double) value)) return ''
    String text = value.toString()
    if (text.contains(',') || text.contains('"') || text.contains('\n'))
        return '"' + text.replace('"', '""') + '"'
    return text
}

String safeIdentifier(String value, String field) {
    if (value == null || !(value ==~ /[A-Za-z0-9._-]+/))
        throw new IllegalArgumentException(
            "${field} must contain only letters, numbers, period, underscore or hyphen."
        )
    return value
}

String resolveChannelName(String token, int fallbackIndex) {
    def channels = getCurrentImageData().getServer().getMetadata().getChannels()
    def found = channels.find {
        it.getName()?.toLowerCase()?.contains(token.toLowerCase())
    }?.getName()
    if (found != null) return found
    if (channels == null || channels.size() <= fallbackIndex)
        throw new IllegalStateException("Cannot resolve channel '${token}'.")
    return channels[fallbackIndex].getName()
}

// -------------------------------------------------------------------------
// Classifier JSON helpers
// -------------------------------------------------------------------------
Double findConstantThreshold(JsonElement element) {
    if (element == null || element.isJsonNull()) return null
    if (element.isJsonObject()) {
        JsonObject object = element.getAsJsonObject()
        if (object.has('type') &&
                object.get('type').getAsString() == 'op.threshold.constant' &&
                object.has('thresholds')) {
            JsonArray thresholds = object.getAsJsonArray('thresholds')
            if (thresholds.size() > 0) return thresholds.get(0).getAsDouble()
        }
        for (Map.Entry<String, JsonElement> entry : object.entrySet()) {
            Double found = findConstantThreshold(entry.getValue())
            if (found != null) return found
        }
    } else if (element.isJsonArray()) {
        for (JsonElement child : element.getAsJsonArray()) {
            Double found = findConstantThreshold(child)
            if (found != null) return found
        }
    }
    return null
}

double readClassifierThreshold(File classifierFile) {
    if (!classifierFile.isFile())
        throw new FileNotFoundException(
            "Classifier JSON not found: ${classifierFile}"
        )
    JsonElement root = JsonParser.parseString(classifierFile.getText('UTF-8'))
    Double threshold = findConstantThreshold(root)
    if (threshold == null || Double.isNaN(threshold))
        throw new IllegalStateException(
            "Constant threshold not found in ${classifierFile.name}."
        )
    return threshold
}

String replaceLastConstantThreshold(String text, double newThreshold) {
    def pattern = ~/(?s)"type"\s*:\s*"op\.threshold\.constant".*?"thresholds"\s*:\s*\[\s*([-+0-9.eE]+)\s*\]/
    def matcher = pattern.matcher(text)
    int start = -1
    int end = -1
    while (matcher.find()) {
        start = matcher.start(1)
        end = matcher.end(1)
    }
    if (start < 0 || end < 0)
        throw new IllegalStateException(
            'Constant threshold location was not found in classifier JSON.'
        )
    String value = String.format(
        java.util.Locale.US, '%.4f', newThreshold
    )
    return text.substring(0, start) + value + text.substring(end)
}

void writeClassifierThreshold(File classifierFile, double threshold) {
    if (!classifierFile.isFile())
        throw new FileNotFoundException(
            "Classifier JSON not found: ${classifierFile}"
        )
    String updated = replaceLastConstantThreshold(
        classifierFile.getText('UTF-8'), threshold
    )
    classifierFile.setText(updated, 'UTF-8')
}

String findAreaMeasurementKey(List<String> names,
                              String prefix,
                              String classLabel) {
    String label = classLabel.toLowerCase()
    return names.find { String name ->
        String lower = name.toLowerCase()
        name.startsWith(prefix + ':') &&
            lower.contains(label) &&
            lower.contains('area') &&
            (name.endsWith('µm^2') || name.endsWith('um^2'))
    }
}

// -------------------------------------------------------------------------
// Validate mode and resolve the pseudonymous image mapping
// -------------------------------------------------------------------------
if (!(RUN_MODE in ['CALIBRATE', 'QUANTIFY']))
    throw new IllegalArgumentException(
        "RUN_MODE must be CALIBRATE or QUANTIFY; found '${RUN_MODE}'."
    )

def mappingFile = new File(buildFilePath(PROJECT_BASE_DIR, 'plp_image_map.csv'))
if (!mappingFile.isFile())
    throw new FileNotFoundException(
        'plp_image_map.csv was not found in the QuPath project directory.'
    )

def mappingLines = mappingFile.readLines('UTF-8').findAll {
    !it.trim().isEmpty()
}
if (mappingLines.isEmpty() ||
        mappingLines[0].trim() != 'source_image_name,image_id,batch_id')
    throw new IllegalArgumentException(
        'plp_image_map.csv must have header: source_image_name,image_id,batch_id'
    )

def imageMap = [:]
mappingLines.drop(1).eachWithIndex { String line, int index ->
    def fields = line.split(',', -1).collect { it.trim() }
    if (fields.size() != 3 || fields.any { it.isEmpty() })
        throw new IllegalArgumentException(
            "Invalid plp_image_map.csv row ${index + 2}."
        )
    if (imageMap.containsKey(fields[0]))
        throw new IllegalArgumentException(
            "Duplicate source_image_name in plp_image_map.csv: ${fields[0]}"
        )
    imageMap[fields[0]] = [
        imageId: safeIdentifier(fields[1], 'image_id'),
        batchId: safeIdentifier(fields[2], 'batch_id')
    ]
}
def declaredBatchIds = imageMap.values().collect { it.batchId } as Set
if (declaredBatchIds.size() != 1)
    throw new IllegalArgumentException(
        'This frozen public classifier set supports exactly one declared batch_id.'
    )

String sourceImageName = getCurrentImageData().getServer().getMetadata().getName()
if (!imageMap.containsKey(sourceImageName))
    throw new IllegalArgumentException(
        'Current scanner image name has no plp_image_map.csv entry.'
    )
String imageId = imageMap[sourceImageName].imageId
String batchId = imageMap[sourceImageName].batchId

File classifierDirectory = new File(buildFilePath(
    PROJECT_BASE_DIR, 'classifiers', 'pixel_classifiers'
))
File classifierGmFile = new File(classifierDirectory, CLASSIFIER_GM + '.json')
File classifierWmFile = new File(classifierDirectory, CLASSIFIER_WM + '.json')
File classifierAfFile = new File(classifierDirectory, CLASSIFIER_AF + '.json')

// -------------------------------------------------------------------------
// CALIBRATE: derive fixed batch thresholds, write JSONs and stop
// -------------------------------------------------------------------------
if (RUN_MODE == 'CALIBRATE') {
    clearDetectionsRobust()
    def allAnnotations = getAnnotationObjects()
    if (allAnnotations == null || allAnnotations.isEmpty())
        throw new IllegalStateException('No annotations found for calibration.')

    def expectedClasses = ([
        CLS_NO_TISSUE,
        CLS_GM_BACKGROUND,
        CLS_GM_SIGNAL,
        CLS_WM_BACKGROUND,
        CLS_WM_SIGNAL,
        CLS_AF
    ] as Set)
    def calibrationAnnotations = allAnnotations.findAll {
        expectedClasses.contains(it.getPathClass()?.getName())
    }
    def observedClasses = calibrationAnnotations.collect {
        it.getPathClass()?.getName()
    } as Set
    def missingClasses = expectedClasses - observedClasses
    if (!missingClasses.isEmpty())
        throw new IllegalStateException(
            "Missing calibration ROI classes: ${missingClasses.sort()}"
        )

    String fitcName = resolveChannelName('fitc', 1)
    String intensityJson =
        '{"pixelSizeMicrons":' + CALIBRATION_PIXEL_SIZE_UM +
        ',"region":"ROI","tileSizeMicrons":' + CALIBRATION_TILE_SIZE_UM +
        ',"channel1":false,"channel2":true,"channel3":false,"channel4":false' +
        ',"doMean":false,"doStdDev":false,"doMinMax":true,"doMedian":true' +
        ',"doHaralick":false}'

    calibrationAnnotations.each { it.getMeasurementList().clear() }
    selectObjects(calibrationAnnotations)
    runPlugin('qupath.lib.algorithms.IntensityFeaturesPlugin', intensityJson)

    String medianKey = String.format(
        'ROI: %.2f µm per pixel: %s: Median',
        CALIBRATION_PIXEL_SIZE_UM,
        fitcName
    )
    String maximumKey = String.format(
        'ROI: %.2f µm per pixel: %s: Max',
        CALIBRATION_PIXEL_SIZE_UM,
        fitcName
    )

    def valuesByClass = [:].withDefault { [medians: [], maxima: []] }
    calibrationAnnotations.each { annotation ->
        String className = annotation.getPathClass().getName()
        valuesByClass[className].medians << getMeasurementValue(
            annotation, medianKey
        )
        valuesByClass[className].maxima << getMeasurementValue(
            annotation, maximumKey
        )
    }

    // The historical implementation summarizes multiple background ROI
    // maxima by their median, and multiple signal ROI medians by their median.
    double noTissueBackgroundMaximum = medianWithoutNaN(
        valuesByClass[CLS_NO_TISSUE].maxima
    )
    double gmBackgroundMaximum = medianWithoutNaN(
        valuesByClass[CLS_GM_BACKGROUND].maxima
    )
    double gmSignalMedian = medianWithoutNaN(
        valuesByClass[CLS_GM_SIGNAL].medians
    )
    double wmBackgroundMaximum = medianWithoutNaN(
        valuesByClass[CLS_WM_BACKGROUND].maxima
    )
    double wmSignalMedian = medianWithoutNaN(
        valuesByClass[CLS_WM_SIGNAL].medians
    )
    double afSignalMedian = medianWithoutNaN(
        valuesByClass[CLS_AF].medians
    )

    def requiredValues = [
        noTissueBackgroundMaximum,
        gmBackgroundMaximum,
        gmSignalMedian,
        wmBackgroundMaximum,
        wmSignalMedian,
        afSignalMedian
    ]
    if (requiredValues.any { Double.isNaN((double) it) })
        throw new IllegalStateException(
            'Calibration produced a missing intensity summary.'
        )
    if (gmSignalMedian <= gmBackgroundMaximum ||
            wmSignalMedian <= wmBackgroundMaximum ||
            afSignalMedian <= noTissueBackgroundMaximum)
        throw new IllegalStateException(
            'Calibration signal must exceed its corresponding background.'
        )

    double thresholdGm = interpolateThreshold(
        gmBackgroundMaximum, gmSignalMedian, ALPHA_PLP
    )
    double thresholdWm = interpolateThreshold(
        wmBackgroundMaximum, wmSignalMedian, ALPHA_PLP
    )
    double thresholdAf = interpolateThreshold(
        noTissueBackgroundMaximum, afSignalMedian, ALPHA_AF
    )
    if (thresholdAf <= Math.max(thresholdGm, thresholdWm))
        throw new IllegalStateException(
            'AF threshold must exceed both PLP thresholds for area subtraction.'
        )

    double previousThresholdGm = readClassifierThreshold(classifierGmFile)
    double previousThresholdWm = readClassifierThreshold(classifierWmFile)
    double previousThresholdAf = readClassifierThreshold(classifierAfFile)
    writeClassifierThreshold(classifierGmFile, thresholdGm)
    writeClassifierThreshold(classifierWmFile, thresholdWm)
    writeClassifierThreshold(classifierAfFile, thresholdAf)

    File calibrationDirectory = new File(buildFilePath(
        PROJECT_BASE_DIR, 'calibration'
    ))
    calibrationDirectory.mkdirs()
    File calibrationOutput = new File(
        calibrationDirectory,
        "plp_threshold_calibration_${batchId}.csv"
    )
    def calibrationHeader = [
        'batch_id',
        'alpha_plp',
        'alpha_af',
        'gm_background_roi_maximum_median',
        'gm_signal_roi_median_median',
        'wm_background_roi_maximum_median',
        'wm_signal_roi_median_median',
        'no_tissue_roi_maximum_median',
        'af_signal_roi_median_median',
        'previous_gm_threshold',
        'previous_wm_threshold',
        'previous_af_threshold',
        'calibrated_gm_threshold',
        'calibrated_wm_threshold',
        'calibrated_af_threshold'
    ]
    def calibrationRow = [
        batchId,
        ALPHA_PLP,
        ALPHA_AF,
        gmBackgroundMaximum,
        gmSignalMedian,
        wmBackgroundMaximum,
        wmSignalMedian,
        noTissueBackgroundMaximum,
        afSignalMedian,
        previousThresholdGm,
        previousThresholdWm,
        previousThresholdAf,
        thresholdGm,
        thresholdWm,
        thresholdAf
    ]
    calibrationOutput.setText(
        calibrationHeader.join(',') + '\n' +
        calibrationRow.collect { csvValue(it) }.join(',') + '\n',
        'UTF-8'
    )
    getProjectEntry().saveImageData(getCurrentImageData())
    println "CALIBRATION COMPLETE: ${calibrationOutput}"
    return
}

// -------------------------------------------------------------------------
// QUANTIFY: apply frozen classifiers and subtract AF in area space
// -------------------------------------------------------------------------
double thresholdGm = readClassifierThreshold(classifierGmFile)
double thresholdWm = readClassifierThreshold(classifierWmFile)
double thresholdAf = readClassifierThreshold(classifierAfFile)
if (thresholdAf <= Math.max(thresholdGm, thresholdWm))
    throw new IllegalStateException(
        'AF threshold must exceed both PLP thresholds for area subtraction.'
    )

clearDetectionsRobust()
def allAnnotations = getAnnotationObjects()
if (allAnnotations == null || allAnnotations.isEmpty())
    throw new IllegalStateException('No tissue annotations found.')

def tissueAnnotations = allAnnotations.findAll { annotation ->
    String className = annotation.getPathClass()?.getName()
    className == CLASS_GM || className == CLASS_WM
}
if (tissueAnnotations.isEmpty())
    throw new IllegalStateException(
        "No '${CLASS_GM}' or '${CLASS_WM}' annotations found."
    )

def gmAnnotations = tissueAnnotations.findAll {
    it.getPathClass()?.getName() == CLASS_GM
}
def wmAnnotations = tissueAnnotations.findAll {
    it.getPathClass()?.getName() == CLASS_WM
}
tissueAnnotations.each { it.getMeasurementList().clear() }

if (!gmAnnotations.isEmpty()) {
    selectObjects(gmAnnotations)
    addPixelClassifierMeasurements(CLASSIFIER_GM, PREFIX_GM)
}
if (!wmAnnotations.isEmpty()) {
    selectObjects(wmAnnotations)
    addPixelClassifierMeasurements(CLASSIFIER_WM, PREFIX_WM)
}
selectObjects(tissueAnnotations)
addPixelClassifierMeasurements(CLASSIFIER_AF, PREFIX_AF)

File outputDirectory = new File(buildFilePath(
    PROJECT_BASE_DIR, 'exports', 'cortical_plp'
))
outputDirectory.mkdirs()
File outputFile = new File(
    outputDirectory,
    "${imageId}_plp_area_fraction.csv"
)

def outputHeader = [
    'image_id',
    'batch_id',
    'tissue',
    'roi_area_um2',
    'plp_positive_area_raw_um2',
    'af_positive_area_um2',
    'plp_positive_area_corrected_um2',
    'plp_percent_raw',
    'af_percent',
    'plp_percent_corrected',
    'plp_classifier',
    'plp_threshold',
    'af_classifier',
    'af_threshold'
]
def rows = []

tissueAnnotations.each { annotation ->
    String regionClass = annotation.getPathClass().getName()
    boolean isGm = regionClass == CLASS_GM
    String tissue = isGm ? 'GM' : 'WM'
    String plpClassifier = isGm ? CLASSIFIER_GM : CLASSIFIER_WM
    String plpPrefix = isGm ? PREFIX_GM : PREFIX_WM
    double plpThreshold = isGm ? thresholdGm : thresholdWm

    List<String> names = measurementNames(annotation)
    String plpAreaKey = findAreaMeasurementKey(
        names, plpPrefix, POSITIVE_CLASS_LABEL
    )
    String plpIgnoreAreaKey = findAreaMeasurementKey(
        names, plpPrefix, IGNORE_CLASS_LABEL
    )
    String afAreaKey = findAreaMeasurementKey(
        names, PREFIX_AF, POSITIVE_CLASS_LABEL
    )
    String afIgnoreAreaKey = findAreaMeasurementKey(
        names, PREFIX_AF, IGNORE_CLASS_LABEL
    )
    if ([plpAreaKey, plpIgnoreAreaKey, afAreaKey, afIgnoreAreaKey].any {
            it == null
        })
        throw new IllegalStateException(
            "Required area measurement was not found for image_id=${imageId}, tissue=${tissue}."
        )

    double plpArea = getMeasurementValue(annotation, plpAreaKey)
    double plpIgnoreArea = getMeasurementValue(annotation, plpIgnoreAreaKey)
    double afArea = getMeasurementValue(annotation, afAreaKey)
    double afIgnoreArea = getMeasurementValue(annotation, afIgnoreAreaKey)
    if ([plpArea, plpIgnoreArea, afArea, afIgnoreArea].any {
            Double.isNaN((double) it)
        })
        throw new IllegalStateException(
            "Area measurement is missing for image_id=${imageId}, tissue=${tissue}."
        )

    double roiAreaFromPlp = plpArea + plpIgnoreArea
    double roiAreaFromAf = afArea + afIgnoreArea
    double areaTolerance = Math.max(1.0d, roiAreaFromPlp * 1.0e-6d)
    if (roiAreaFromPlp <= 0 ||
            Math.abs(roiAreaFromPlp - roiAreaFromAf) > areaTolerance)
        throw new IllegalStateException(
            "Classifier ROI areas disagree for image_id=${imageId}, tissue=${tissue}."
        )

    double correctedArea = Math.max(plpArea - afArea, 0.0d)
    double plpPercentRaw = 100.0d * plpArea / roiAreaFromPlp
    double afPercent = 100.0d * afArea / roiAreaFromPlp
    double plpPercentCorrected = 100.0d * correctedArea / roiAreaFromPlp

    rows << [
        imageId,
        batchId,
        tissue,
        roiAreaFromPlp,
        plpArea,
        afArea,
        correctedArea,
        plpPercentRaw,
        afPercent,
        plpPercentCorrected,
        plpClassifier,
        plpThreshold,
        CLASSIFIER_AF,
        thresholdAf
    ]
}

StringBuilder csv = new StringBuilder()
csv.append(outputHeader.join(',')).append('\n')
rows.each { row ->
    csv.append(row.collect { csvValue(it) }.join(',')).append('\n')
}
outputFile.setText(csv.toString(), 'UTF-8')
getProjectEntry().saveImageData(getCurrentImageData())
println "QUANTIFICATION COMPLETE: ${outputFile}"
