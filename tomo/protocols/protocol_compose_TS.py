# **************************************************************************
# *
# * Authors:     Alberto García Mena (alberto.garcia@cnb.csic.es)
# *              Scipion Team
# *
# * National Center of Biotechnology, CSIC, Spain
# *
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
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
import logging
import time
import traceback
from glob import glob
from os.path import join, getmtime, exists
from statistics import mean
from typing import Union, List, Tuple, Optional, Counter
from pwem.emlib.image.image_readers import ImageStack, ImageReadersRegistry
from pwem.objects import SetOfMicrographs
from pwem.protocols import EMProtocol
from pyworkflow import BETA
from pyworkflow.object import Pointer, Set, Integer
from pyworkflow.protocol import ProtStreamingBase, BooleanParam, LEVEL_ADVANCED, StringParam, \
    PathParam, PointerParam, IntParam, GE, LE, FloatParam
from pyworkflow.utils import cyanStr, yellowStr, removeBaseExt, redStr, magentaStr
from pyworkflow.utils.retry_streaming import retry_on_sqlite_lock
from tomo.convert.mdoc import MDoc, TiltMetadata
from tomo.objects import SetOfTiltSeries, TiltSeries, TiltImage, TomoAcquisition
from tomo.protocols.protocol_streaming_base import TomoStreamingBase, TerminalCheck, iterItemsByIds
from pwem.objects.data import Micrograph

logger = logging.getLogger(__name__)
OUT_TS_SET = "tiltSeries"
MC_EVEN_ODD_ATTRIBUTE = '_mcEvenOddMics'


class ProtComposeTS(EMProtocol, ProtStreamingBase, TomoStreamingBase):
    """ Compose in streaming a set of tilt series based on a set of micrographs and mdoc files.
    A time parameter is available for the streaming behaviour: Time to next tilt
    """
    _devStatus = BETA
    _label = 'Compose Tilt Series'
    _possibleOutputs = {OUT_TS_SET: SetOfTiltSeries}
    numberOfThreads = Integer(3)

    def __init__(self, **args):
        super().__init__(**args)
        self.time4NextTS_current = time.time()
        self.processedMdocs = set()
        self.processedIds = set()
        self.listOfMics = None
        # Input micrographs seen but not composed yet, and the highest id read so far
        self._pendingMics = {}
        self._micsWatermark = 0
        # Whether the input is closed and every micrograph it declares has been seen
        self._micsComplete = False
        self._micsTerminal = TerminalCheck()
        self.inMicsAcq = None
        self.sRate = None

    @classmethod
    def worksInStreaming(cls):
        return True

    # -------------------------- DEFINES AND STEPS -----------------------
    def _defineParams(self, form):
        form.addSection(label='Import')

        form.addParam('inputMicrographs', PointerParam,
                      pointerClass='SetOfMicrographs',
                      important=True,
                      label="Input micrographs",
                      help='Select the SetOfMicrographs to import.')

        form.addParam('filesPath', PathParam,
                      label="Path with the *.mdoc files for each tilt series",
                      help="Root directory of the tilt-series. "
                           "Use of * will work for multiple characters or ? for a single one. "
                           "Also [ ] can specify ranges.")

        form.addParam('mdocPattern', PathParam,
                      label="Mdoc pattern",
                      default="*.mdoc",
                      help="Pattern that should match for mdoc files."
                           "Use of * will work for multiple characters or ? for a single one. "
                           "Also [ ] can specify ranges.")

        form.addParam('excludedWords', StringParam,
                      label="Exclusion words",
                      default="",
                      help="Space separated words that will be used to exclude mdoc files that "
                           "could be listed with the above parameters.")

        group = form.addGroup('Tilt axis angle')
        group.addParam('isTomo5', BooleanParam,
                       default=False,
                       label="Rotate the tilt axis (only if read from mdoc)?",
                       help="If these mdocs were generated by Tomography 5  or other "
                            "software packages that have a different definition of the tilt "
                            "axis angle, check this box to ensure it is converted "
                            "properly: -1 * TiltAxisAngle - 90.")
        group.addParam('manualTiltAxisAngle', FloatParam,
                       allowsNull=True,
                       label="Tilt axis angle (deg.)",
                       help="The tilt axis angle value read from the mdoc files will be "
                            "ignored and the value considered will be the introduced one.")

        form.addParam('doEvenOdd', BooleanParam,
                      default=False,
                      label='Compose the odd/even tilt-series?')

        form.addParam('minNumTilts', IntParam,
                      default=3,
                      label='Min number of tilts allowed in a mdoc file',
                      help='If the number of tilts is lower than the value provided, the corresponding '
                           'mdoc file will be skipped.')

        form.addParam('percentTiltsRequired', IntParam,
                      default=50,
                      label="Percent of tilts required (%)",
                      expertLevel=LEVEL_ADVANCED,
                      validators=[GE(50), LE(100)],
                      help="Percentage of tilts in a TiltSeries required to compose the TiltSeries. "
                           "With this parameter, it is possible to generate a TiltSeries without certain tilts, "
                           "caused by a faulty movie or a failure in alignment.")

        form.addSection('Streaming')
        form.addParam('time4NextTilt', StringParam,
                      default="3m",
                      label="Time for the next tilt",
                      help="When the protocol runs in streaming; this parameter determine the delay "
                           "until the next tilt is "
                           "registered in the mdoc file. After "
                           "timeout, the mdoc file is not updated, the tilt series "
                           "is considered as processed. "
                           "The minimum time recommended is 20 secs (20s). "
                           "For PACEtomo acquisiton, please "
                           "increase this time according to your acquisition. "
                           "A correct format is an integer number in "
                           "seconds or the following syntax: {days}d {hours}h "
                           "{minutes}m {seconds}s separated by spaces "
                           "e.g: 1d 2h 20m 15s,  10m 3s, 1h, 20s or 25")

    # -------------------------- STEPS functions ------------------------------
    def stepsGeneratorStep(self):
        closeSetStepDeps = []
        inputSet = self.getInMics()
        self.sRate = inputSet.getSamplingRate()
        self.inMicsAcq = inputSet.getAcquisition()
        # The output is the durable record of what is done: on Continue, nothing published is composed again
        outTsSet = getattr(self, OUT_TS_SET, None)
        publishedTsIds = set(outTsSet.getTSIds()) if outTsSet else set()

        scheduledTsIds = {}  # {tsId: mdoc file it is composed from}
        while True:
            if self._streamingMustStop():
                logger.info(yellowStr('The run is over, no more tilt series will be composed.'))
                break
            # Read before discovering: once the producer is closed, this poll sees everything it holds
            inputClosed = not inputSet.isStreamOpen()
            mdocList = self.findMdocs()
            self.processedMdocs.update(mdoc for mdoc in mdocList if MDoc.normalizeTSId(mdoc)[0] in publishedTsIds)
            with self._lock:
                self._discoverInMics(inputSet, inputClosed)
            # Pending mdocs only: one removed from disk once processed must not keep the run polling
            if self._micsComplete and self.processedMdocs.issuperset(mdocList):
                logger.info(cyanStr('Input set closed.'))
                self._insertFunctionStep(self.closeOutputSetsStep,
                                         prerequisites=closeSetStepDeps,
                                         needsGPU=False)
                break

            self.listOfMics = list(self._pendingMics.values())
            nonProcessedMdocs = [mdoc for mdoc in mdocList if mdoc not in self.processedMdocs]
            if nonProcessedMdocs:
                logger.info(cyanStr(f'List of mdocs available to compose: {nonProcessedMdocs}'))
            for mdocFn in nonProcessedMdocs:
                tsId = MDoc.normalizeTSId(mdocFn)[0]
                if tsId in scheduledTsIds:
                    # Two mdoc files can name the same tilt series (e.g. one kept aside next to the one in use):
                    # composing both would publish it twice and write the stack of the first with the second
                    logger.info(yellowStr(f'{mdocFn} gives the same tsId ({tsId}) as {scheduledTsIds[tsId]}: '
                                          f'skipping it. Use the exclusion words to choose which one to compose.'))
                    self.processedMdocs.add(mdocFn)
                    continue
                matchOk, failedTs, mdoc, tiltMdSorted, micsSorted = self._isMdocOk(mdocFn)
                if failedTs or (not matchOk and self._micsComplete):
                    # If failedTs --> The tilt-series won't be considered anymore to generate the steps
                    # If not matchOk and the input set is closed, that mdoc will be considered as processed
                    # to avoid neverending executions in case of more mdocs than files are present in the
                    # working directory
                    self.processedMdocs.add(mdocFn)
                    continue
                if not matchOk:
                    # The tilt-series will not be discarded because there may be data
                    # still pending to come
                    continue
                # Only persistable arguments: Continue rebuilds the step from them
                cTsPid = self._insertFunctionStep(self.composeTsStep,
                                                  mdocFn,
                                                  [mic.getObjId() for mic in micsSorted],
                                                  prerequisites=[],
                                                  needsGPU=False)
                closeSetStepDeps.append(cTsPid)
                logger.info(cyanStr(f"Steps created for mdoc file = {mdocFn}"))
                self.processedMdocs.add(mdocFn)
                scheduledTsIds[tsId] = mdocFn

            time.sleep(10)
            if inputSet.isStreamOpen():
                with self._lock:
                    inputSet.loadAllProperties()  # refresh status for the streaming

    @retry_on_sqlite_lock(log=logger)
    def composeTsStep(self, mdocFn: str, micIds: List[int]):
        tsId = MDoc.normalizeTSId(mdocFn)[0]
        with self._lock:
            outTsSet = getattr(self, OUT_TS_SET, None)
            if outTsSet and tsId in outTsSet.getTSIds():
                # Published by a previous execution of this step, e.g. before a Continue: its stack is not rewritten
                logger.info(cyanStr(f'tsId = {tsId} - already in the output, skipping.'))
                return
        try:
            errorMsg, mdoc = self.readMdocContents(mdocFn)
            if errorMsg:
                raise Exception(errorMsg)
            tiltMd, mics = self._pairTilts(mdoc.getTiltsMetadata(), self._loadInMics(micIds))
            self.generateOutTs(mdoc, tiltMd, mics)
        except Exception as e:
            logger.error(redStr(f'tsId = {MDoc.normalizeTSId(mdocFn)[0]} - the output generation '
                                f'failed with the exception {e}. '
                                f'Skipping...'))
            logger.error(traceback.format_exc())

    def closeOutputSetsStep(self):
        self._closeOutputSet()
        outTsSet = getattr(self, OUT_TS_SET, None) or []
        if not outTsSet or (outTsSet and len(outTsSet) == 0):
            raise Exception(f'No output {OUT_TS_SET} were generated. Please check the '
                            f'Output Log > run.stdout and run.stderr')
        # The set is generated and the tilt-series are added, but they are empty (error
        # during the data registering process
        if outTsSet and len(outTsSet) > 0:
            if all([len(ts) == 0 for ts in outTsSet]):
                raise Exception(f'Output {OUT_TS_SET} is empty. This may happen if there '
                                f'was an error during the data registering. Please check the '
                                f'Output Log > run.stdout and run.stderr')

    # --------------------------- UTILS functions -----------------------------
    def getInMicsPointer(self) -> Pointer:
        return self.inputMicrographs

    def getInMics(self) -> SetOfMicrographs:
        return self.getInMicsPointer().get()

    def _discoverInMics(self, inputSet: SetOfMicrographs, producerClosed: bool):
        """Add to the pending micrographs only the ones not read yet.

        The input is read above the highest id seen, so a poll costs the new micrographs and not the
        whole history. A producer working in parallel (e.g. the motion correction) publishes its ids out of
        order: whenever the input declares more micrographs than were seen, the ids visible below the highest
        one are recovered, open producer or not. The input counts as complete (self._micsComplete) only once
        the producer is closed and every micrograph it declares has been seen.
        """
        for micId in self.processedIds.intersection(self._pendingMics):
            del self._pendingMics[micId]
        for mic in inputSet.iterItems(where='id > %d' % self._micsWatermark):
            self._pendingMics[mic.getObjId()] = mic.clone()
        self._micsWatermark = max(self._pendingMics, default=self._micsWatermark)
        knownIds = self.processedIds.union(self._pendingMics)
        if len(knownIds) < inputSet.getSize():
            lateIds = sorted(set(inputSet.getUniqueValues('id')) - knownIds)
            for mic in self._loadInMics(lateIds):
                self._pendingMics[mic.getObjId()] = mic
        if not producerClosed:
            self._micsComplete = False
            return
        knownCount = len(self.processedIds.union(self._pendingMics))
        self._micsComplete = self._micsTerminal.isComplete(inputSet.getSize(), knownCount, 'input micrographs')

    def _loadInMics(self, micIds: List[int]) -> List[Micrograph]:
        """The input micrographs behind micIds, in that order, without reading the whole Set."""
        with self._lock:
            micsDict = {mic.getObjId(): mic.clone() for mic in iterItemsByIds(self.getInMics(), micIds)}
        missingIds = [micId for micId in micIds if micId not in micsDict]
        if missingIds:
            raise Exception(f'Input micrographs not found: {missingIds}')
        return [micsDict[micId] for micId in micIds]

    @staticmethod
    def _pairTilts(tiltsMdList: List[TiltMetadata], mics: List[Micrograph]) \
            -> Tuple[Tuple[TiltMetadata], Tuple[Micrograph]]:
        """The mdoc tilts that have a micrograph, paired with it by file name and sorted by angle."""
        micsBNamesDict = {removeBaseExt(mic.getMicName()): mic for mic in mics}
        pairs = [(tiltMd, micsBNamesDict[removeBaseExt(tiltMd.getAngleMovieFile())]) for tiltMd in tiltsMdList
                 if removeBaseExt(tiltMd.getAngleMovieFile()) in micsBNamesDict]
        pairs.sort(key=lambda x: float(x[0].getTiltAngle()))
        return tuple(zip(*pairs)) if pairs else ((), ())

    def _isMdocOk(self, mdocFn: str) \
            -> Tuple[bool, bool, Optional[MDoc], Optional[Tuple[TiltMetadata]], Optional[Tuple[Micrograph]]]:
        """
        matchOk, failedTs, tiltMdSorted, micsSorted
        :param mdocFn: mdoc filename.
        :return: Tuple[matchOk, failedTs, tiltMdSorted, micsSorted], where:
            - matchOK: bool to indicate if a tilt-series was successfully matched to a mdoc file.
            - failedTs: bool used to register if there was a problem with the tilt-series matched, e.g.
              the percentage of tilts is lower than the allowed by the user and no new data is expected
              to come as the set is closed.
            - mdoc: MDoc object containing the mdoc file data.
            - tiltMdSorted: list of TiltMetadata, sorted by angle.
            - micsSorted: list of Micrograph, sorted to follow the same order as the tiltMdSorted.
        """
        matchOk, failedTs, mdoc, tiltMdSorted, micsSorted = False, True, None, None, None
        # Check the exclusion words
        if self.isMdocBanned(mdocFn):
            self.processedMdocs.add(mdocFn)
            return matchOk, failedTs, mdoc, tiltMdSorted, micsSorted

        # Check the time from the last mdoc file update to consider it closed
        time4NextTilt = self.time4NextTilt.toSeconds()
        if time.time() - getmtime(mdocFn) < time4NextTilt:
            logger.info(cyanStr(f'Waiting for the next tilt of {mdocFn}'))
            failedTs = False
            return matchOk, failedTs, mdoc, tiltMdSorted, micsSorted

        # Read the mdoc contents
        errorMsg, mdoc = self.readMdocContents(mdocFn)
        if errorMsg:
            logger.info(yellowStr(errorMsg))
            self.processedMdocs.add(mdocFn)
            return matchOk, failedTs, mdoc, tiltMdSorted, micsSorted

        # Match the stack files from the motion-corrected mics and from the mdoc
        matchOk, failedTs, tiltMdSorted, micsSorted = self.matchTs(mdoc)
        return matchOk, failedTs, mdoc, tiltMdSorted, micsSorted

    def findMdocs(self) -> List[str]:
        """
        :return: return a sorted by date list of all mdoc files in the path
        """
        fpath = self.filesPath.get()
        mdocList = glob(join(fpath, self.mdocPattern.get()))
        if mdocList:
            mdocList.sort(key=getmtime)
        else:
            logger.info(cyanStr(f'No .mdoc files found in path = {fpath}'))
        return mdocList

    def isMdocBanned(self, mdocFn: str) -> bool:
        for bannedWord in self.excludedWords.getListFromValues(caster=str):
            if bannedWord in mdocFn:
                logger.info(yellowStr(f"mdoc {mdocFn} contains the exclusion "
                                      f"word {bannedWord}. Skipping..."))
                return True
        return False

    def readMdocContents(self, mdocFn: str) -> Tuple[str, Optional[MDoc]]:
        logger.info(cyanStr(f'Reading mdoc file: {mdocFn}...'))
        mdoc = MDoc(mdocFn)
        try:
            mdoc.read(ignoreFilesValidation=True)
            # Check the tilt axis
            self._getTiltAxisAngle(mdoc)
        except Exception as e:
            errorMsg = f'Mdoc file {mdocFn} did not pass the format validation with exception {e}'
            return errorMsg, None

        tiltsMdList = mdoc.getTiltsMetadata()
        nImgs = len(tiltsMdList)
        minNumTilts = self.minNumTilts.get()
        if nImgs < minNumTilts:
            errorMsg = (f'Mdoc error -> Mdoc file {mdocFn} contains less [{nImgs}] '
                        f'than minimum allowed [{minNumTilts}].')
            return errorMsg, None
        return '', mdoc

    def matchTs(self, mdoc: Optional[MDoc]) \
            -> Tuple[bool, bool, Optional[Tuple[TiltMetadata]], Optional[Tuple[Micrograph]]]:
        """
        matchOk, failedTs, tiltMdSorted, micsSorted
        :param mdoc: MDoc object containing the mdoc file data
        :return: Tuple[matchOk, failedTs, tiltMdSorted, micsSorted], where:
            - matchOK: bool to indicate if a tilt-series was successfully matched to a mdoc file.
            - failedTs: bool used to register if there was a problem with the tilt-series matched, e.g.
              the percentage of tilts is lower than the allowed by the user and no new data is expected
              to come as the set is closed.
            - tiltMdSorted: list of TiltMetadata, sorted by angle.
            - micsSorted: list of Micrograph, sorted to follow the same order as the tiltMdSorted.
        """
        if mdoc is None:
            return False, True, None, None
        mdocFn = mdoc.getFileName()
        tiltsMdList = mdoc.getTiltsMetadata()
        nTilts = len(tiltsMdList)

        tiltsMdSorted, micsSorted = self._pairTilts(tiltsMdList, self.listOfMics)
        nMicsMatched = len(tiltsMdSorted)
        # Until every micrograph the input declares is seen, a missing tilt may still arrive
        if nMicsMatched < nTilts and not self._micsComplete:
            logger.info(cyanStr(f"{mdocFn} -> {nTilts - nMicsMatched} micrographs are not yet available "
                                f"to compose the TiltSeries. Waiting for the tilts to compose..."))
            logger.info(cyanStr(f'Tilts on the mdoc file: {nTilts}'))
            logger.info(cyanStr(f'Motion-corrected tilts found: {nMicsMatched}'))
            return False, False, None, None

        if self._micsComplete:
            percentTiltsAvailable = int(100 * nMicsMatched / nTilts)
            percentTiltsReq = self.percentTiltsRequired.get()
            logger.info(cyanStr(f'Percent tilts available: {percentTiltsAvailable}'))
            logger.info(cyanStr(f'Percent tilts required: {percentTiltsReq}'))
            if percentTiltsAvailable < percentTiltsReq:
                logger.info(yellowStr(
                    f'The mdoc file {mdocFn} will not provide a TiltSeries because'
                    f' {nTilts - nMicsMatched} micrographs ({percentTiltsAvailable}%) are '
                    f'not available to compose the TiltSeries. Modify the parameter '
                    f'"Percent of tilts required" parameter (advanced) if you want this '
                    f'TiltSeries to be generated.'))
                self.processedMdocs.add(mdocFn)
                return False, True, None, None

        logger.info(cyanStr(f'Micrographs matched for the mdoc file: {nMicsMatched}'))
        return True, False, tiltsMdSorted, micsSorted

    def _getTiltAxisAngle(self, mdoc: MDoc) -> float:
        # Manually introduced
        manualTiltAxisAngle = self.manualTiltAxisAngle.get()
        if manualTiltAxisAngle:
            return manualTiltAxisAngle
        # Read from mdoc
        mdocTiltAxisAngle = mdoc.getTiltAxisAngle()
        if not mdocTiltAxisAngle:
            raise Exception(f'Unable to read the tilt axis angle from the mdoc file {mdoc.getFileName()}.')
        return -1 * mdocTiltAxisAngle - 90 if self.isTomo5.get() else mdocTiltAxisAngle

    def generateOutTs(self,
                      mdoc: MDoc,
                      tiltsMd: Tuple[TiltMetadata],
                      mics: Tuple[Micrograph]):
        tsId = mdoc.getTsId()
        # MOUNT THE STACKS -----------------------------------------------------------------
        logger.info(cyanStr(f'{tsId} - mounting the stack/s...'))
        tsFn = self._getOutTsFName(tsId)
        properties = {"sr": self.sRate}
        tsStack = ImageStack(properties=properties)
        doEvenOdd = self.doEvenOdd.get()
        oddEvenMics = getattr(mics[0], MC_EVEN_ODD_ATTRIBUTE, None)
        tsStackEven = ImageStack()
        tsStackOdd = ImageStack()
        tsFnEven = ''
        tsFnOdd = ''
        if doEvenOdd:
            tsFnEven = self._getOutTsFName(tsId, suffix='_even')
            tsFnOdd = self._getOutTsFName(tsId, suffix='_odd')
            tsStackEven = ImageStack(properties=properties)
            tsStackOdd = ImageStack(properties=properties)

        for mic in mics:
            # Add immage to the stack
            tsStack.append(ImageReadersRegistry.open(mic.getFileName()))
            if doEvenOdd and isinstance(oddEvenMics, list):
                # Odd / even
                oddEvenMics = getattr(mic, MC_EVEN_ODD_ATTRIBUTE)
                tsStackOdd.append(ImageReadersRegistry.open(oddEvenMics[0]))
                tsStackEven.append(ImageReadersRegistry.open(oddEvenMics[1]))

        ImageReadersRegistry.write(tsStack, tsFn, isStack=True)
        if oddEvenMics:
            ImageReadersRegistry.write(tsStackOdd, tsFnOdd, isStack=True)
            ImageReadersRegistry.write(tsStackEven, tsFnEven, isStack=True)

        # COMPOSE THE TILT-SERIES ---------------------------------------------------------
        logger.info(cyanStr(f'{tsId} - composing the tilt series...'))
        # Every tilt image is built before anything is published: a failure here leaves the
        # tilt series out of the output, so Continue composes it again instead of keeping it partial
        acq = self._genTomoAcquisition(mdoc, tiltsMd)
        tiltImages = []
        minAngle = 999
        maxAngle = -999
        initialDose = 999
        accumDose = -999
        for index, (tiltMd, mic) in enumerate(zip(tiltsMd, mics), start=1):
            ti = TiltImage()
            acqOrder = int(tiltMd.getAcqOrder())
            tiltAngle = float(tiltMd.getTiltAngle())
            ti.setTsId(tsId)
            ti.setTiltAngle(tiltAngle)
            ti.setIndex(index)
            ti.setFileName(tsFn)
            ti.setSamplingRate(self.sRate)
            ti.setAcquisitionOrder(acqOrder)
            ti.setOddEven([tsFnOdd, tsFnEven] if doEvenOdd else [])
            # Acquisition
            micAcq = mic.getAcquisition()
            tiAcq = acq.clone()
            # Initial and accumulated doses may be zero if the mdoc does not contain the data
            # needed to calculate it.
            inDose = max(tiltMd.getIncomingDose(), micAcq.getDosePerFrame() * (acqOrder - 1))
            cumDose = max(tiltMd.getAccumDose(), micAcq.getDosePerFrame() * acqOrder)
            tiAcq.setDoseInitial(inDose)
            tiAcq.setAccumDose(cumDose)
            ti.setAcquisition(tiAcq)
            tiltImages.append(ti)
            # Update the values needed for the acquisition of the tilt-series
            minAngle = min(tiltAngle, minAngle)
            maxAngle = max(tiltAngle, maxAngle)
            initialDose = min(inDose, initialDose)
            accumDose = max(cumDose, accumDose)

        with self._lock:
            tsSet = self._getOutputTsSet()
            ts = TiltSeries(tsId=tsId)
            tsSet.setAcquisition(acq)
            tsSet.append(ts)
            for ti in tiltImages:
                ts.append(ti)
            self.processedIds.update(mic.getObjId() for mic in mics)

            tsAcq = ts.getAcquisition()
            tsAcq.setDoseInitial(initialDose)
            tsAcq.setAccumDose(accumDose)
            tsAcq.setAngleMin(minAngle)
            tsAcq.setAngleMax(maxAngle)
            ts.setAcquisition(tsAcq)
            # Data persistence
            ts.write()
            tsSet.update(ts)
            tsSet.write()
            self._store(tsSet)
            for outputName in self._possibleOutputs.keys():
                output = getattr(self, outputName, None)
                if isinstance(output,Set):
                    output.close()

    def _genTomoAcquisition(self,
                            mdoc: MDoc,
                            tiltsMdList: Tuple[TiltMetadata]) -> TomoAcquisition:
        nImgs = len(tiltsMdList)
        inMicsVoltage = self.inMicsAcq.getVoltage()
        inMicsMagnification = self.inMicsAcq.getMagnification()
        voltage = inMicsVoltage if inMicsVoltage else mdoc.getVoltage()
        magnification = inMicsMagnification if inMicsMagnification else mdoc.getMagnification()
        acq = TomoAcquisition()
        acq.setVoltage(voltage)
        acq.setMagnification(magnification)
        acq.setSphericalAberration(self.inMicsAcq.getSphericalAberration())
        acq.setAmplitudeContrast(self.inMicsAcq.getAmplitudeContrast())
        acq.setDosePerFrame(self.inMicsAcq.getDosePerFrame())
        acq.setAngleMin(float(tiltsMdList[0].getTiltAngle()))
        acq.setAngleMax(float(tiltsMdList[-1].getTiltAngle()))
        step = round(mean([float(tiltsMdList[i + 1].getTiltAngle()) -
                           float(tiltsMdList[i].getTiltAngle()) for i in
                           range(nImgs - 1)]))
        acq.setStep(step)
        acq.setAccumDose(float(tiltsMdList[-1].getAccumDose()))
        acq.setTiltAxisAngle(self._getTiltAxisAngle(mdoc))
        return acq

    def _getOutputTsSet(self) -> SetOfTiltSeries:
        tsSet = getattr(self, OUT_TS_SET, None)
        if isinstance(tsSet, SetOfTiltSeries):
            tsSet.enableAppend()
        else:
            tsSet = SetOfTiltSeries.create(self._getPath(), template='tiltseries', suffix='_composed')
            tsSet.setSamplingRate(self.sRate)
            tsSet.setStreamState(Set.STREAM_OPEN)
            self._defineOutputs(**{OUT_TS_SET: tsSet})
            self._defineSourceRelation(self.inputMicrographs, tsSet)
        return tsSet

    def _getOutTsFName(self, tsId: str, suffix: str = '') -> str:
        return self._getExtraPath(f'{tsId}{suffix}.mrcs')

    def _validate(self):
        errorMsgs = []
        oddEvenMics = getattr(self.getInMics()[1], MC_EVEN_ODD_ATTRIBUTE, None)
        if self.doEvenOdd.get() and not oddEvenMics:
            errorMsgs.append('Odd/Even tilt-series were requested to be composed, '
                             'but the motion-corrected micrographs introduced do '
                             'not have the in their metadata.')
        return errorMsgs

    def _summary(self):
        summary = [f'Path with the *.mdoc files for each tilt series:{self.filesPath.get()}\n']
        summaryF = self._getExtraPath("summary.txt")
        if not exists(summaryF):
            summary.append("No summary file yet.")
        else:
            summaryF = open(summaryF, "r")
            for line in summaryF.readlines():
                summary.append(line.rstrip())
            summaryF.close()
        return summary
