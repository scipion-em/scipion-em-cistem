# **************************************************************************
# *
# * Authors:     Josue Gomez BLanco (josue.gomez-blanco@mcgill.ca) [1]
# *              J.M. De la Rosa Trevin (delarosatrevin@scilifelab.se) [2]
# *              Grigory Sharov (gsharov@mrc-lmb.cam.ac.uk) [3]
# *
# * [1] Department of Anatomy and Cell Biology, McGill University
# * [2] SciLifeLab, Stockholm University
# * [3] MRC Laboratory of Molecular Biology (MRC-LMB)
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

import os
import time
from collections import OrderedDict
from datetime import datetime

import pyworkflow.utils as pwutils
from pyworkflow.constants import PROD
from pyworkflow.object import Boolean, Set
from pwem.protocols import ProtCTFMicrographs
from pwem.objects import CTFModel
from pwem import emlib

from .program_ctffind import ProgramCtffind
from .protocol_streaming_base import CistemStreamingBase

# Module level: these helpers are called unbound on light test harnesses.
CTF_STEP_NAMES = ('estimateCtfStep', 'estimateCtfListStep')

class CistemProtCTFFind(ProtCTFMicrographs, CistemStreamingBase):
    """
    Estimates the Contrast Transfer Function (CTF) parameters of cryo-EM
    micrographs using CTFFIND. The protocol evaluates the optical effects
    introduced by the electron microscope and determines parameters such as
    defocus, astigmatism, and phase shift, which are essential for accurate
    downstream reconstruction and image processing. More info:
        https://grigoriefflab.umassmed.edu/ctffind4

    AI Generated:

    CTFFIND CTF Estimation (CistemProtCTFFind) — User Manual
        Overview

        The CTFFIND CTF Estimation protocol determines the optical transfer
        characteristics of cryo-EM micrographs by analyzing their frequency
        patterns. In cryo-electron microscopy, the Contrast Transfer Function
        describes how different spatial frequencies are affected by the imaging
        conditions of the microscope. Accurate estimation of these parameters is
        one of the most important preprocessing steps because nearly all later
        stages of reconstruction depend on reliable CTF correction.

        For biological users, this protocol is typically applied immediately
        after motion correction and before particle picking or classification.
        The resulting defocus and astigmatism measurements are critical for
        achieving high-resolution reconstructions and for evaluating the overall
        quality of the dataset.

        Inputs and General Workflow

        The protocol operates on a collection of micrographs or associated power
        spectra derived from them. In most workflows, users provide motion-
        corrected micrographs directly, allowing the protocol to compute the
        corresponding frequency-domain information internally. Alternatively,
        externally generated power spectra may be supplied when preprocessing
        pipelines already include spectral estimation steps.

        During execution, the protocol evaluates the oscillatory signal present
        in the Fourier transform of each micrograph and identifies the optical
        parameters that best explain the observed Thon ring patterns. The
        resulting CTF models are then associated with the corresponding
        micrographs and become available for downstream cryo-EM processing.

        Biological Importance of Accurate CTF Estimation

        Correct CTF estimation directly influences the interpretability and
        resolution of cryo-EM reconstructions. Poorly estimated defocus values
        propagate errors throughout the processing workflow, reducing map
        quality and potentially introducing artifacts into reconstructed
        structures.

        In practical biological studies, datasets often contain micrographs
        acquired under slightly different optical conditions. The protocol
        allows each image to be analyzed independently so that local variations
        in defocus and astigmatism can be accurately captured. This becomes
        particularly important in high-resolution single-particle analysis,
        where small inaccuracies can significantly limit the final resolution.

        Phase Shift Estimation

        The protocol supports phase shift estimation for datasets collected
        using phase plates. In these experiments, the microscope intentionally
        modifies image contrast to improve visualization of weakly scattering
        biological specimens. Estimating the phase shift correctly is essential
        because inaccurate values may distort the recovered structural signal.

        Biological users should define realistic phase shift search ranges that
        reflect the acquisition conditions used during data collection. Very
        broad or inconsistent search ranges may reduce stability and lead to
        unreliable solutions.

        Use of Power Spectra

        In some workflows, users may choose to estimate CTF parameters directly
        from precomputed power spectra instead of raw micrographs. This approach
        can be useful in automated acquisition systems or specialized facility
        pipelines where spectral preprocessing has already been optimized.

        However, the quality of the provided spectra strongly determines the
        robustness of the estimation. Poor spectral normalization, excessive
        masking, or contamination may interfere with accurate fitting of the
        Thon rings.

        Interpretation of Results

        After execution, the protocol generates a CTF model for each processed
        micrograph. These models contain the estimated optical parameters and
        associated diagnostic information used throughout the remainder of the
        cryo-EM workflow.

        From a biological perspective, users should inspect the consistency of
        the estimated defocus values across the dataset. Large variations may
        indicate acquisition instability, ice thickness heterogeneity, charging
        effects, or contamination. Likewise, unusually high astigmatism values
        can reflect microscope misalignment or data collection problems.

        The generated power spectrum diagnostic images are particularly useful
        for visual quality control. Well-defined and continuous Thon rings
        generally indicate reliable estimation and good micrograph quality,
        whereas weak or discontinuous rings may reveal drift, poor vitrification,
        contamination, or low signal-to-noise conditions.

        Streaming and High-Throughput Workflows

        The protocol is compatible with streaming-oriented cryo-EM workflows,
        allowing CTF estimation to proceed as new micrographs become available.
        This capability is especially important in modern automated facilities,
        where rapid feedback during acquisition helps users detect imaging
        problems early and optimize microscope conditions in real time.

        In high-throughput environments, streaming estimation can significantly
        accelerate decision-making by enabling immediate assessment of defocus
        distributions, phase shift stability, and overall dataset quality while
        data collection is still ongoing.

        Practical Recommendations

        In routine biological practice, it is generally advisable to begin with
        conservative default parameters and carefully inspect the resulting
        diagnostic spectra before processing the entire dataset. Consistent Thon
        ring visibility across multiple micrographs is often the best indicator
        of stable acquisition conditions.

        For phase-plate datasets, users should pay particular attention to the
        selected phase shift search limits and verify that estimated values are
        biologically and experimentally reasonable. Excessively noisy
        micrographs or images containing crystalline ice contamination may
        produce unstable estimations and are often best excluded from further
        processing.

        When working at very high resolution, accurate calibration of pixel size,
        voltage, spherical aberration, and amplitude contrast becomes especially
        important because small parameter inaccuracies can affect downstream
        refinement quality.

        Final Perspective

        CTF estimation is one of the foundational steps of cryo-EM image
        processing because it defines how microscope optics have altered the
        recorded biological signal. Reliable estimation enables accurate
        correction of imaging artifacts and establishes the basis for high-
        resolution structural interpretation.

        For most cryo-EM projects, careful inspection of CTF quality and
        thoughtful interpretation of the resulting parameters are as important
        as the numerical estimation itself. Stable optical measurements,
        consistent Thon ring patterns, and biologically plausible defocus values
        are key indicators of a high-quality dataset suitable for reliable
        downstream reconstruction.
    """
    _label = 'ctffind'
    _devStatus = PROD
    recalculate = Boolean(False, objDoStore=False)  # Legacy July 2024: to fake old recalculate param
    # that is still used in the ProtCTFMicrographs (to be removed)

    def _defineParams(self, form):
        ProgramCtffind.defineInputParams(form)
        ProgramCtffind.defineProcessParams(form)
        self._defineStreamingParams(form)

    def _defineCtfParamsDict(self):
        ProtCTFMicrographs._defineCtfParamsDict(self)
        # Recover amplitude contrast from the first input micrograph
        if self._params.get('ampContrast') is None:
            inputMics = self.getInputMicrographs()
            mic = inputMics.getFirstItem()
            if mic is not None:
                acq = mic.getAcquisition()
                ampContrast = acq.getAmplitudeContrast()
                if ampContrast is not None:
                    self._params['ampContrast'] = float(ampContrast)

        self._ctfProgram = ProgramCtffind(self)

    # -------------------------- STEPS functions ------------------------------
    def _insertAllSteps(self):
        """Insert only the resumable streaming generator."""
        self._insertFunctionStep(self.resumableStepGeneratorStep,
                                 str(datetime.now()),
                                 needsGPU=False)

    def resumableStepGeneratorStep(
            self,
            timestamp,
    ):
        """Run the generator as a unique step on every resume."""
        self.stepsGeneratorStep()

    def stepsGeneratorStep(self):
        """Discover, process and publish CTFs incrementally."""
        self._defineCtfParamsDict()

        self.micDict = OrderedDict()
        self._pendingMics = OrderedDict()
        self._knownMicIds = set()
        self.streamClosed = False
        self.finished = False
        self.initialIds = self._insertInitialSteps()

        self._restoreProcessedMicsFromPersistentState()

        while not self.finished:
            # A failed step makes the executor stop and then join every
            # thread, this generator included: keep polling and the run
            # hangs for good with nothing left to do.
            if self._streamingMustStop():
                break

            self._checkNewInput()
            self._checkNewOutput()

            if self.finished:
                break

            sleepOnWait = self._getStreamingSleepOnWait()

            if sleepOnWait > 0:
                self._streamingSleepOnWait()
            else:
                # The legacy streaming default is zero because polling was
                # driven externally by _stepsCheck. A generator must yield
                # CPU while waiting for new input or processing completion.
                time.sleep(1)

    def _stepsCheck(self):
        """Persist steps created by the generator, without legacy polling."""
        if getattr(
                self,
                "_newSteps",
                False,
        ):
            self.updateSteps()

    def _insertInitialSteps(self):
        """No filesystem initialization is required for streaming state."""
        return []

    # The generator inserts steps while the executor runs them: a step can
    # start as soon as it exists, so its micrograph is in micDict before it
    # (pwem fills micDict only once the whole list has its steps).
    def _insertCtfStep(self, mic, prerequisites, *args):
        self.micDict[mic.getMicName()] = mic
        return ProtCTFMicrographs._insertCtfStep(self, mic, prerequisites, *args)

    def _insertCtfListStep(self, micList, prerequisites, *args):
        for mic in micList:
            self.micDict[mic.getMicName()] = mic
        return ProtCTFMicrographs._insertCtfListStep(self, micList, prerequisites, *args)

    def estimateCtfStep(self, micName, *args):
        """Estimate one CTF without filesystem completion markers.

        The persisted protocol-step status is the completion authority.
        """
        mic = self.micDict[micName]

        self.info("Estimating CTF of micrograph: %s " % mic.getObjId())

        self._estimateCTF(mic, *args)

    def estimateCtfListStep(
            self,
            micNameList,
            *args,
    ):
        """Estimate a CTF batch without filesystem completion markers."""
        micList = [self.micDict[micName] for micName in micNameList]

        self.info("Estimating CTF for micrographs: %s"
                  % [mic.getObjId() for mic in micList])

        self._estimateCtfList(micList, *args)

    def _doCtfEstimation(self, mic, **kwargs):
        """ Run ctffind with required parameters.
        :param mic: input mic object
        :param kwargs: dict with arguments
        """
        if self.usePowerSpectra:
            micFn = mic._powerSpectra.getFileName()
            powerSpectraPix = self.psSampling
        else:
            micFn = mic.getFileName()
            powerSpectraPix = None
        micDir = self._getTmpPath('mic_%06d' % mic.getObjId())
        micFnMrc = os.path.join(micDir, pwutils.replaceBaseExt(micFn, 'mrc'))

        try:
            # Create micrograph dir and convert here (instead of
            # outside this try) so a missing/corrupted micrograph is
            # caught and logged per-micrograph, like every other
            # failure in this function, instead of raising uncaught
            # and crashing the whole protocol via the single-mic
            # streaming step, which has no exception boundary of its
            # own around _estimateCTF.
            pwutils.makePath(micDir)

            if not os.path.exists(micFn):
                raise FileNotFoundError(
                    "Missing input micrograph: %s" % micFn)

            if micFn.endswith('.mrc'):
                pwutils.createAbsLink(os.path.abspath(micFn), micFnMrc)
            else:
                ih = emlib.image.ImageHandler()
                ih.convert(micFn, micFnMrc, emlib.DT_FLOAT)

            program, args = self._ctfProgram.getCommand(
                micFn=micFnMrc,
                powerSpectraPix=powerSpectraPix,
                ctffindOut=self._getCtfOutPath(mic),
                ctffindPSD=self._getPsdPath(mic),
                **kwargs)
            self.runJob(program, args)

            pwutils.cleanPath(micDir)

        except Exception as e:
            self.error("ERROR: Ctffind has failed for %s. %s" % (
                micFnMrc, self._getErrorFromCtffindTxt(mic, e)))

    def _getErrorFromCtffindTxt(self, mic, e):
        """ Parse output log for errors.
        :param mic: input mic object
        :return: the error string
        """
        file = self._getCtfOutPath(mic)
        try:
            with open(file, "r") as fh:
                for line in fh.readlines():
                    if "Error:" in line:
                        return line.split("Error:")[-1]
        except OSError:
            pass
        return e

    def _estimateCTF(self, mic, *args):
        """ Redefined func from the base class. """
        self._doCtfEstimation(mic)

    def _getFinishedCtfMicNames(self):
        """Return micrographs represented by finished CTF processing steps.

        A micrograph estimated again in this run (its earlier result was
        unusable) only counts once its new step has finished: its old step
        finished too, and publishing on that would drop it once more.
        """
        finished = self._collectStepArgKeys(CTF_STEP_NAMES)
        retried = getattr(self, '_retriedMicNames', None)

        if retried:
            finishedNow = self._collectStepArgKeys(CTF_STEP_NAMES,
                                                   includePrevious=False)
            finished = {name for name in finished
                        if name not in retried or name in finishedNow}

        return finished

    def _getScheduledCtfMicNames(self):
        """Return micrographs represented by persisted CTF steps."""
        return self._collectStepArgKeys(CTF_STEP_NAMES, onlyFinished=False)

    def _hasActiveStreamingWork(self):
        """Micrographs scheduled or waiting for a batch, not yet published."""
        return bool(getattr(self, 'micDict', None)
                    or getattr(self, '_pendingMics', None))

    def _restoreProcessedMicsFromPersistentState(self):
        """Place the watermark past what a previous run already published.

        A published CTF carries the object id of its micrograph, so the
        output Set alone says where discovery can restart - no need to walk
        the input looking for names. Micrographs that were estimated but
        never published come back as gaps and get published on the first
        output check, which is cheaper than keeping them out of the stream.
        """
        self._lastInputId = getattr(self, '_lastInputId', 0)

        publishedIds = self._getOutputIdSet(
            getattr(self, 'outputCTF', None))

        if not publishedIds:
            return

        watermark, gapIds = self._resumeWatermarkWithGaps(
            self.getInputMicrographs(), publishedIds)

        self._lastInputId = max(self._lastInputId, watermark)
        self._knownMicIds.update(publishedIds)
        self._resumeGapIds = gapIds

    def _checkNewOutput(self):
        """Publish finished CTF steps without filesystem sidecars.

        Processing completion comes from persisted step state. Publication
        state comes from the logical output Set. This makes resume and
        streaming independent of DONE marker files.
        """
        if getattr(
            self,
            "finished",
            False,
        ):
            return

        finishedMicNames = self._getFinishedCtfMicNames()

        # micDict holds what has been scheduled and not published yet, so
        # only that has to be looked at - never every micrograph seen so far.
        newDone = [
            mic
            for micName, mic in self.micDict.items()
            if micName in finishedMicNames
        ]

        allDone = (
            len(newDone) == len(self.micDict)
            and not self._pendingMics
        )

        self.finished = self.streamClosed and allDone

        streamMode = Set.STREAM_CLOSED if self.finished else Set.STREAM_OPEN

        if newDone:
            self._updateOutputCTFSet(newDone, streamMode)

            for mic in newDone:
                self.micDict.pop(mic.getMicName(), None)
        elif not self.finished:
            if allDone:
                self._streamingSleepOnWait()

            return

        if self.finished:
            self._updateStreamState(streamMode)
            self._failIfNoCtfWasEstimated()

    def _failIfNoCtfWasEstimated(self):
        """A failed micrograph is left out, not published as -999; the run
        fails only when that happened to every micrograph."""
        if not getattr(self, '_knownMicIds', None):
            return

        output = getattr(self, 'outputCTF', None)

        if output is None or output.getSize() == 0:
            raise Exception("No CTF could be estimated for any of the %d "
                            "micrographs; see the errors above. Continue "
                            "estimates them again."
                            % len(self._knownMicIds))

    def _checkNewInput(self):
        """Discover new micrographs from the logical Set.

        The input Set itself is authoritative. Do not use a storage
        filename or filesystem modification time as a change detector.
        """
        micDict, self.streamClosed = self._loadInputList()

        newMics = list(micDict.values())

        if newMics:
            self._insertNewMicsSteps(newMics)

            # pwem only takes whole batches; whatever it left out has to be
            # offered again, because discovery will not find it twice.
            for mic in newMics:
                if mic.getMicName() in self.micDict:
                    self._pendingMics.pop(mic.getMicName(), None)

            self.updateSteps()

    def _loadSet(
            self,
            inputSet,
            SetClass,
            getKeyFunc,
    ):
        """Discover the items added since the last poll.

        Only ids above the watermark are queried and only those items are
        hydrated, so a poll costs what just arrived instead of everything
        the stream has produced. Items a batch has not taken yet stay in
        _pendingMics and are offered again next time, since the watermark
        will never look back at them.
        """
        self.debug(
            "Discovering new items from the logical input set."
        )

        newItems, producerClosed, terminalConsistent = (
            self._discoverNewInputItems(
                inputSet,
                '_lastInputId',
                self._knownMicIds,
            )
        )

        gapIds = getattr(self, '_resumeGapIds', None)

        if gapIds:
            newItems = (
                self._loadLogicalSetItemsByIds(inputSet, gapIds)
                + newItems
            )
            self._resumeGapIds = set()

        scheduledMicNames = self._getScheduledCtfMicNames()

        for item in newItems:
            itemId = item.getObjId()

            if itemId in self._knownMicIds:
                continue

            self._knownMicIds.add(itemId)

            itemKey = getKeyFunc(item)

            if itemKey in self.micDict:
                continue

            if itemKey in scheduledMicNames:
                if self._ctfResultIsUsable(item):
                    # Already estimated by an earlier run: it only needs
                    # publishing, so it must not be scheduled a second time.
                    self.micDict[itemKey] = item
                    continue

                # Its earlier estimation failed: estimate it again.
                self._retriedMicNames = getattr(
                    self, '_retriedMicNames', set())
                self._retriedMicNames.add(itemKey)

            self._pendingMics[itemKey] = item

        streamClosed = producerClosed and terminalConsistent

        return OrderedDict(self._pendingMics), streamClosed

    def _createCtfModel(self, mic, updateSampling=False):
        """ Redefined func from the base class.

        A missing or unusable result raises instead of becoming a -999 CTF:
        pwem then leaves the micrograph out of the output and lists it as
        failed. ctffind's text output is kept: it is what tells, on a
        Continue, whether this micrograph was estimated.
        """
        psd = self._getPsdPath(mic)
        ctfModel = self._ctfProgram.parseOutputAsCtf(self._getCtfOutPath(mic),
                                                     self._getCtfAvrotPath(mic),
                                                     psdFile=psd)

        if not isUsableCtf(ctfModel):
            raise ValueError("No usable CTF estimation for micrograph %s"
                             % mic.getObjId())

        ctfModel.setMicrograph(mic)

        return ctfModel

    def _ctfResultIsUsable(self, mic):
        """Whether an earlier run left a usable estimation for ``mic``."""
        try:
            self._createCtfModel(mic.clone())
        except Exception:
            return False

        return True

    def _createOutputStep(self):
        """ Do nothing in streaming case. """
        pass

    # -------------------------- INFO functions -------------------------------
    def _validateStreamingThreads(self):
        """The generator holds one thread for the whole run.

        One more thread is reserved by the step executor, so fewer than
        three threads leaves nothing to actually estimate CTFs with.
        """
        if self.numberOfThreads.get() < 3:
            return ['Ctffind streaming requires at least 3 threads.']

        return []

    def _validate(self):
        errors = self._validateStreamingThreads()

        if self.inputType == 0:
            errors.append('Movie CTF estimation is not supported yet.')

        if self.usePowerSpectra:
            mic = self._getFirstMic()
            if not hasattr(mic, "_powerSpectra"):
                errors.append("Input micrographs do not have associated power spectra.")
            else:
                self.psSampling = mic._powerSpectra.getSamplingRate()

        valueStep = round(self.stepPhaseShift.get(), 2)
        valueMin = round(self.minPhaseShift.get(), 2)
        valueMax = round(self.maxPhaseShift.get(), 2)

        if not (self.minPhaseShift < self.maxPhaseShift and
                valueStep <= (valueMax - valueMin) and
                0. <= valueMax <= 180.):
            errors.append('Wrong values for phase shift search.')

        return errors

    def _citations(self):
        return ["Mindell2003", "Rohou2015", "Elferich2024"]

    def _methods(self):
        methods = []
        if self.inputMicrographs.get() is not None:
            methods.append("We calculated the CTF of %s using CTFFind. "
                           % self.getObjectTag('inputMicrographs'))
            methods.append(self.methodsVar.get(''))
            if hasattr(self, 'outputCTF'):
                methods.append('Output CTFs: %s' % self.getObjectTag('outputCTF'))

        return methods

    # -------------------------- UTILS functions ------------------------------
    def _getMicExtra(self, mic, suffix):
        """ Return a file in extra direction with root of micFn.
        :param mic: input mic object
        :param suffix: file extension
        """
        return self._itemScopedPath(mic, pwutils.removeBaseExt(
            os.path.basename(mic.getFileName())) + '_' + suffix)

    def _getPsdPath(self, mic):
        return self._getMicExtra(mic, 'ctf.mrc')

    def _getCtfOutPath(self, mic):
        return self._getMicExtra(mic, 'ctf.txt')

    def _getCtfAvrotPath(self, mic):
        return self._getMicExtra(mic, 'ctf_avrot.txt')

    def _getCTFModel(self, defocusU, defocusV, defocusAngle, psdFile):
        ctf = CTFModel()
        ctf.setStandardDefocus(defocusU, defocusV, defocusAngle)
        ctf.setPsdFile(psdFile)

        return ctf

    def _getFirstMic(self):
        """ Get first mic in the input set only once. """
        return self.getInputMicrographs().getFirstItem()
