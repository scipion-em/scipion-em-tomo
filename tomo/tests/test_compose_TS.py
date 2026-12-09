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
import json
import os
import time
from os.path import join
from typing import Optional
from unittest import mock

import mrcfile
import numpy as np

import pyworkflow.protocol.constants as cons
from pwem.objects import SetOfMovies, SetOfMicrographs, Micrograph, Acquisition
from pwem.protocols import ProtImportMovies
from pyworkflow.object import Set
from pyworkflow.protocol.protocol import FunctionStep
from pyworkflow.tests import setupTestProject
from pyworkflow.utils import magentaStr, cyanStr
from . import DataSet, RE_STA_TUTO_MOVIES, DataSetRe4STATuto, DataSet_RE_STA_TUTO_MOVIES, TS_03, TS_54
from .test_base_centralized_layer import TestBaseCentralizedLayer
from .protocol_test_utils import SyntheticInputsTest, ANGLES, countReads, HiddenItems
from tomo.convert.mdoc import MDoc
from tomo.objects import SetOfTiltSeries, TiltSeries, TiltImage
from tomo.protocols import protocol_compose_TS
from tomo.protocols.protocol_compose_TS import ProtComposeTS, OUT_TS_SET
from motioncorr.protocols import ProtMotionCorrNewStreaming


class TestTestTomoComposeTS(TestBaseCentralizedLayer):
    binFactor = 2

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.ds = DataSet.getDataSet(RE_STA_TUTO_MOVIES)
        cls.runPrevProtocols()

    @classmethod
    def runPrevProtocols(cls):
        print(cyanStr('--------------------------------- RUNNING PREVIOUS PROTOCOLS ---------------------------------'))
        cls._runPreviousProtocols()
        print(
            cyanStr('\n-------------------------------- PREVIOUS PROTOCOLS FINISHED ---------------------------------'))

    @classmethod
    def _runPreviousProtocols(cls):
        importedMovies = cls._runImportMovies()
        cls.mcMovies = cls._runAlignMovies(importedMovies)

    @classmethod
    def _runImportMovies(cls, blackList=None) -> Optional[SetOfMovies]:
        print(magentaStr("\n==> Importing the movies:\n"))
        protMovieImport = cls.newProtocol(ProtImportMovies,
                                          importFrom=ProtImportMovies.IMPORT_FROM_FILES,
                                          filesPath=cls.ds.getFile(DataSet_RE_STA_TUTO_MOVIES.framesDir.name),
                                          filesPattern='*.mrc',
                                          blacklistSet=blackList,
                                          voltage=DataSetRe4STATuto.voltage.value,
                                          magnification=DataSetRe4STATuto.magnification.value,
                                          sphericalAberration=DataSetRe4STATuto.sphericalAb.value,
                                          amplitudeContrast=DataSetRe4STATuto.amplitudeContrast.value,
                                          samplingRate=DataSetRe4STATuto.unbinnedPixSize.value,
                                          doseInitial=DataSetRe4STATuto.initialDose.value,
                                          dosePerFrame=DataSetRe4STATuto.dosePerTiltImg.value)

        cls.launchProtocol(protMovieImport)
        return getattr(protMovieImport, 'outputMovies', None)

    @classmethod
    def _runAlignMovies(cls, movies: SetOfMovies) -> Optional[SetOfMicrographs]:
        print(magentaStr("\n==> Running the motion correction with Motioncorr:\n"))
        protMc = cls.newProtocol(ProtMotionCorrNewStreaming,
                                 inputMovies=movies,
                                 binFactor=2,
                                 doApplyDoseFilter=True,
                                 splitEvenOdd=True)
        cls.launchProtocol(protMc)
        return getattr(protMc, protMc._possibleOutputs.micrographsDW.name, None)

    @classmethod
    def _runComposeTS(cls,
                      doEvenOdd: bool = False,
                      percentTiltsRequired: int = 80,
                      time4NextTilt: int = 20) -> Optional[SetOfTiltSeries]:
        print(magentaStr("\n==> Running the composeTS:"))
        print(magentaStr(f"\t- Odd/Even: {doEvenOdd}\n"))
        protComposeTS = cls.newProtocol(ProtComposeTS,
                                        objLabel=f'Compose ts, oe = {doEvenOdd}',
                                        inputMicrographs=cls.mcMovies,
                                        filesPath=cls.ds.getFile(DataSet_RE_STA_TUTO_MOVIES.framesDir.name),
                                        mdocPattern='*mrc.mdoc',
                                        doEvenOdd=doEvenOdd,
                                        percentTiltsRequired=percentTiltsRequired,
                                        time4NextTilt=time4NextTilt)

        cls.launchProtocol(protComposeTS)
        return getattr(protComposeTS, OUT_TS_SET, None)

    def testComposeTs01(self):
        tsSet = self._runComposeTS()
        self._checkTs(tsSet)

    def testComposeTs02(self):
        tsSet = self._runComposeTS(doEvenOdd=True)
        self._checkTs(tsSet, hasOddEven=True)

    def _checkTs(self,
                 tsSet: SetOfTiltSeries,
                 hasOddEven: bool = False):
        self.checkTiltSeries(tsSet,
                             expectedSetSize=2,
                             expectedSRate=DataSet_RE_STA_TUTO_MOVIES.unbinnedPixSize.value * self.binFactor,
                             hasAlignment=False,
                             isHeterogeneousSet=True,
                             hasOddEven=hasOddEven,
                             imported=True,
                             expectedDimensions=DataSet_RE_STA_TUTO_MOVIES.dimsTsBin2Dict.value,
                             testAcqObj=DataSet_RE_STA_TUTO_MOVIES.tsAcqDict.value,
                             anglesCount={TS_03: 5, TS_54: 6})


class TestComposeTsStreaming(SyntheticInputsTest):
    """Streaming contracts of the tilt-series composition generator.

    The generator runs on a real project with real Sets; only the step scheduling and the poll
    sleep are intercepted, so no external dataset is needed.
    """

    def setUp(self):
        super().setUp()
        self.mdocDir = self.dataDir

    # --------------------------- fixtures ---------------------------
    def _writeMdoc(self, tsName, fileName=None):
        lines = ['PixelSpacing = 1.0', 'Voltage = 300', 'Magnification = 50000',
                 '[T = TiltAxisAngle = 85.0  Binning = 1  SpotSize = 7]', '']
        for z, angle in enumerate(ANGLES):
            lines += ['[ZValue = %d]' % z, 'TiltAngle = %s' % angle, 'ExposureDose = 3.0',
                      'SubFramePath = %s_%03d.tif' % (tsName, z), '']
        mdocFn = join(self.mdocDir, fileName or '%s.mdoc' % tsName)
        with open(mdocFn, 'w') as f:
            f.write('\n'.join(lines))
        old = time.time() - 3600  # Older than "time for the next tilt"
        os.utime(mdocFn, (old, old))
        return mdocFn

    def _closedMics(self, tsNames, noDoseMic=None, closed=True):
        """Input of real (tiny) micrographs; noDoseMic names one whose acquisition lacks the dose."""
        mics = SetOfMicrographs(filename=self._newSetFile('mics'))
        mics.setSamplingRate(1.0)
        acq = Acquisition(voltage=300, sphericalAberration=2.7, amplitudeContrast=0.1, magnification=50000)
        acq.setDosePerFrame(3.0)
        mics.setAcquisition(acq)
        self.mics = mics
        self._appendMics(tsNames, noDoseMic=noDoseMic, close=closed)
        return self._publish(mics)

    def _appendMics(self, tsNames, noDoseMic=None, close=True):
        mics, acq = self.mics, self.mics.getAcquisition()
        mics.enableAppend()
        for tsName in tsNames:
            for z in range(len(ANGLES)):
                micName = '%s_%03d.mrc' % (tsName, z)
                with mrcfile.new(join(self.mdocDir, micName), overwrite=True) as mrc:
                    mrc.set_data(np.full((8, 8), z, dtype=np.float32))
                mic = Micrograph(location=join(self.mdocDir, micName))
                mic.setMicName(micName)
                mic.setSamplingRate(1.0)
                micAcq = acq.clone()
                if micName == noDoseMic:
                    micAcq.setDosePerFrame(None)
                mic.setAcquisition(micAcq)
                mics.append(mic)
        mics.setStreamState(Set.STREAM_CLOSED if close else Set.STREAM_OPEN)
        mics.write()

    def _newProtocol(self, micsPointer):
        prot = self.proj.newProtocol(ProtComposeTS, filesPath=self.mdocDir, mdocPattern='*.mdoc', time4NextTilt='20s')
        prot.inputMicrographs.copy(micsPointer)
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        return prot

    def _publishComposed(self, prot, tsId):
        """Publish a composed tilt series the way composeTsStep leaves it."""
        prot.sRate = 1.0
        tsSet = prot._getOutputTsSet()
        ts = TiltSeries(tsId=tsId)
        tsSet.append(ts)
        for index, angle in enumerate(ANGLES, start=1):
            ti = TiltImage(location=(index, prot._getOutTsFName(tsId)))
            ti.setTsId(tsId)
            ti.setTiltAngle(angle)
            ti.setSamplingRate(1.0)
            ts.append(ti)
        tsSet.update(ts)
        tsSet.write()
        prot._store(tsSet)

    def _runComposeGenerator(self, prot, onPoll=None):
        """The tsIds the generator scheduled, and whether it closed the output.

        The scheduled composition steps are kept in self.composeSteps, ready to be executed.
        """
        scheduled, closed = self._runGenerator(prot, protocol_compose_TS, 'composeTsStep', 'closeOutputSetsStep',
                                               onPoll=onPoll)
        self.composeSteps = self.workSteps
        return [MDoc.normalizeTSId(args[0])[0] for args in scheduled], closed

    def testContinueDoesNotComposeAPublishedTiltSeriesAgain(self):
        for tsName in ('TS_01', 'TS_02'):
            self._writeMdoc(tsName)
        prot = self._newProtocol(self._closedMics(['TS_01', 'TS_02']))
        self._publishComposed(prot, 'TS_01')

        # What Continue rebuilds: the same run with every in-memory state lost.
        prot.processedMdocs, prot.processedIds = set(), set()
        scheduled, closed = self._runComposeGenerator(prot)

        self.assertEqual(scheduled, ['TS_02'], "Only the tilt series missing from the output may be composed again; "
                                              "TS_01 is already published and would be duplicated.")
        self.assertTrue(closed)

    def testAProcessedMdocRemovedFromDiskDoesNotKeepTheRunPolling(self):
        mdocFn = self._writeMdoc('TS_01')
        prot = self._newProtocol(self._closedMics(['TS_01']))
        realFind = prot.findMdocs
        calls = []

        def findThenRemove():
            calls.append(1)
            if len(calls) == 2:
                os.remove(mdocFn)  # The user moves it away once its steps exist
            return realFind()

        with mock.patch.object(prot, 'findMdocs', side_effect=findThenRemove):
            scheduled, closed = self._runComposeGenerator(prot)

        self.assertEqual(scheduled, ['TS_01'])
        self.assertTrue(closed, "The input is closed and nothing is pending: the generator must close the output.")

    def testARepeatedCompositionStepPublishesTheTiltSeriesOnce(self):
        self._writeMdoc('TS_01')
        prot = self._newProtocol(self._closedMics(['TS_01']))
        self._runComposeGenerator(prot)
        func, args = self.composeSteps[0]

        # The step ran, published, and is run again (e.g. it was not marked as finished before a crash)
        func(*args)
        func(*args)

        tsIds = list(getattr(prot, OUT_TS_SET).getUniqueValues(TiltSeries.TS_ID_FIELD))
        self.assertEqual(tsIds, ['TS_01'], "The same tilt series must not be published twice.")

    def testAFailedCompositionPublishesNoPartialTiltSeries(self):
        self._writeMdoc('TS_01')
        self._writeMdoc('TS_02')
        # The second tilt of TS_01 cannot be dosed: its composition fails half way through
        prot = self._newProtocol(self._closedMics(['TS_01', 'TS_02'], noDoseMic='TS_01_001.mrc'))
        self._runComposeGenerator(prot)
        for func, args in self.composeSteps:
            func(*args)  # Per tilt-series failures are logged and skipped, never raised

        outTsSet = getattr(prot, OUT_TS_SET)
        self.assertEqual(list(outTsSet.getUniqueValues(TiltSeries.TS_ID_FIELD)), ['TS_02'],
                         "A tilt series whose composition failed must stay unpublished, so Continue composes it again.")
        self.assertEqual([len(ts) for ts in outTsSet], [len(ANGLES)])

    def testACompositionStepRunsFromItsPersistedArguments(self):
        self._writeMdoc('TS_01')
        prot = self._newProtocol(self._closedMics(['TS_01']))
        self._runComposeGenerator(prot)
        func, args = self.composeSteps[0]

        # Continue only has what the step stored, not the objects it was created with
        persisted = json.loads(FunctionStep(func, func.__name__, *args).argsStr.get())
        prot.processedIds = set()
        func(*persisted)

        outTsSet = getattr(prot, OUT_TS_SET, None)
        self.assertIsNotNone(outTsSet, "The step could not compose anything from its persisted arguments: %s" % persisted)
        self.assertEqual([len(ts) for ts in outTsSet], [len(ANGLES)])
        self.assertEqual([ti.getTiltAngle() for ti in outTsSet.getFirstItem().iterItems(orderBy='id')], list(ANGLES))

    def testAFailedRunStopsTheGeneratorWithoutClosingTheOutput(self):
        self._writeMdoc('TS_01')
        prot = self._newProtocol(self._closedMics(['TS_01']))
        prot.setStatus(cons.STATUS_FAILED)

        scheduled, closed = self._runComposeGenerator(prot)

        self.assertEqual(scheduled, [], "The executor is already joining the generator: it must not schedule more work.")
        self.assertFalse(closed)

    def testPollingOnlyReadsTheMicrographsItHasNotSeen(self):
        self._writeMdoc('TS_01')
        self._writeMdoc('TS_02')
        prot = self._newProtocol(self._closedMics(['TS_01'], closed=False))
        patch, read = countReads(prot.getInMics())

        def produce(polls):
            if polls == 3:  # TS_02 arrives after a few idle polls and the producer closes
                self._appendMics(['TS_02'])

        with patch:
            scheduled, closed = self._runComposeGenerator(prot, onPoll=produce)

        self.assertEqual(sorted(scheduled), ['TS_01', 'TS_02'])
        self.assertTrue(closed)
        self.assertEqual(sorted(read), list(range(1, 2 * len(ANGLES) + 1)),
                         "Every poll re-read the whole input instead of only the micrographs not seen yet.")

    def testAMicrographVisibleAfterLaterOnesIsStillComposed(self):
        self._writeMdoc('TS_01')
        prot = self._newProtocol(self._closedMics(['TS_01'], closed=False))
        # id 2 becomes visible only after ids 1 and 3 were seen
        patch, read = countReads(prot.getInMics(), hideOnce=[2])

        def close(polls):
            if polls == 1:
                self._appendMics([])

        with patch:
            scheduled, closed = self._runComposeGenerator(prot, onPoll=close)

        self.assertEqual(scheduled, ['TS_01'])
        self.assertEqual(sorted(self.composeSteps[0][1][1]), [1, 2, 3], "The late micrograph was left out of its tilt series.")

    def testAMicrographVisibleAfterLaterOnesIsComposedWhileTheInputIsOpen(self):
        # A producer working in parallel (e.g. the motion correction) publishes id 2 after id 3
        self._writeMdoc('TS_01')
        prot = self._newProtocol(self._closedMics(['TS_01'], closed=False))
        patch, read = countReads(prot.getInMics(), hideOnce=[2])
        scheduledWhileOpen = []

        def poll(polls):
            if polls == 1:
                scheduledWhileOpen.append(len(self.workSteps))
                self._appendMics([])

        with patch:
            scheduled, closed = self._runComposeGenerator(prot, onPoll=poll)

        self.assertEqual(scheduledWhileOpen, [1], "TS_01 waited for the producer to close to get its late tilt.")
        self.assertEqual(sorted(self.composeSteps[0][1][1]), [1, 2, 3])
        self.assertEqual(sorted(read), [1, 2, 3], "A micrograph was read more than once.")

    def testAClosedInputIsWaitedForUntilAllItsMicrographsAreVisible(self):
        self._writeMdoc('TS_01')
        prot = self._newProtocol(self._closedMics(['TS_01']))
        # The producer closed declaring three micrographs, but the second becomes visible two polls later
        with HiddenItems(prot.getInMics(), [2]) as hidden:
            scheduled, closed = self._runComposeGenerator(prot, onPoll=lambda polls: polls == 2 and hidden.show())

        self.assertEqual(scheduled, ['TS_01'])
        self.assertEqual(sorted(self.composeSteps[0][1][1]), [1, 2, 3], "TS_01 was composed without its second tilt.")
        self.assertTrue(closed)

    def testAClosedInputThatNeverShowsAllItsMicrographsFails(self):
        self._writeMdoc('TS_01')
        prot = self._newProtocol(self._closedMics(['TS_01']))

        with HiddenItems(prot.getInMics(), [2]):
            with self.assertRaisesRegex(RuntimeError, 'not coming', msg="The second tilt of TS_01 was silently left out."):
                self._runComposeGenerator(prot)

    def testTwoMdocsOfTheSameTiltSeriesComposeItOnce(self):
        # Both names give the tsId TS_01 (e.g. an mdoc kept aside next to the one in use)
        self._writeMdoc('TS_01')
        self._writeMdoc('TS_01', fileName='TS_01.mrc_rejecting.mdoc')
        prot = self._newProtocol(self._closedMics(['TS_01']))

        scheduled, closed = self._runComposeGenerator(prot)

        self.assertEqual(scheduled, ['TS_01'], "The same tilt series was composed from two mdoc files.")
        self.assertTrue(closed)

    def testARepeatedCompositionStepLeavesThePublishedStackUntouched(self):
        self._writeMdoc('TS_01')
        prot = self._newProtocol(self._closedMics(['TS_01']))
        self._runComposeGenerator(prot)
        func, args = self.composeSteps[0]
        func(*args)
        stackFn = prot._getOutTsFName('TS_01')
        written = os.stat(stackFn).st_mtime_ns

        time.sleep(0.01)
        func(*args)  # The step is run again (it was not marked as finished before a crash)

        self.assertEqual(os.stat(stackFn).st_mtime_ns, written, "The stack of a published tilt series was rewritten.")
