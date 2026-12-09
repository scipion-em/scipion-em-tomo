# *
# * Authors:     Scipion Team
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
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
# *  e-mail address 'scipion-users@lists.sourceforge.net'
# *
# **************************************************************************
import json
from typing import Optional, Type
from unittest import mock

import pyworkflow.protocol.constants as cons
from pwem import ALIGN_2D
from pyworkflow.protocol.protocol import FunctionStep
from pyworkflow.tests import setupTestProject, DataSet
from pyworkflow.utils import magentaStr, cyanStr, weakImport
from tomo.objects import SetOfTiltSeries
from tomo.protocols import ProtImportTs, protocol_assignTransformationTS
from tomo.protocols.protocol_assignTransformationTS import ProtAssignTransformationMatrixTiltSeries
from tomo.tests import RE4_STA_TUTO, DataSetRe4STATuto, TS_03, TS_54
from tomo.tests.test_base_centralized_layer import TestBaseCentralizedLayer
from tomo.tests.protocol_test_utils import SyntheticInputsTest, ANGLES, countReads, HiddenItems

with weakImport("imod"):
    from imod.constants import OUTPUT_TILTSERIES_NAME
    from imod.protocols import ProtImodImportTransformationMatrix, ProtImodTsNormalization


class TestAssignTransformationTS(TestBaseCentralizedLayer):
    ds = None
    binFactor = 2
    exclusionWords = None
    tsSetNoAlignment = None
    tsSetWithAlignment = None
    tsSetBinned = None

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.ds = DataSet.getDataSet(RE4_STA_TUTO)
        cls._runPrevProtocols()

    @classmethod
    def _runPrevProtocols(cls):
        print(cyanStr('\n--------------------------------- RUNNING PREVIOUS PROTOCOLS '
                      '---------------------------------'))
        cls.exclusionWords = DataSetRe4STATuto.exclusionWordsTs03ts54.value
        # Import TS_03 + TS_54 once (no alignment) — reused across all tests
        cls.tsSetNoAlignment = cls._runImportTs(exclusionWords=cls.exclusionWords)
        # Derive a set with alignment (transform matrices imported via IMOD)
        cls.tsSetWithAlignment = cls._runImportTrMatrix(cls.tsSetNoAlignment)
        # Derive a binned set via IMOD preprocessing (bin 2)
        cls.tsSetBinned = cls._runBinTs(cls.tsSetNoAlignment, binning=cls.binFactor)
        print(cyanStr('\n-------------------------------- PREVIOUS PROTOCOLS FINISHED '
                      '---------------------------------'))

    @classmethod
    def _runImportTs(cls, exclusionWords: Optional[str] = None):
        print(magentaStr("\n==> Importing the tilt series:"))
        protTsImport = cls.newProtocol(ProtImportTs,
                                       filesPath=cls.ds.getFile(DataSetRe4STATuto.tsPath.value),
                                       filesPattern=DataSetRe4STATuto.tsPattern.value,
                                       exclusionWords=exclusionWords,
                                       anglesFrom=2,  # From tlt file
                                       voltage=DataSetRe4STATuto.voltage.value,
                                       magnification=DataSetRe4STATuto.magnification.value,
                                       sphericalAberration=DataSetRe4STATuto.sphericalAb.value,
                                       amplitudeContrast=DataSetRe4STATuto.amplitudeContrast.value,
                                       samplingRate=DataSetRe4STATuto.unbinnedPixSize.value,
                                       doseInitial=DataSetRe4STATuto.initialDose.value,
                                       dosePerFrame=DataSetRe4STATuto.dosePerTiltImgWithTltFile.value,
                                       tiltAxisAngle=DataSetRe4STATuto.tiltAxisAngle.value)
        cls.launchProtocol(protTsImport)
        tsImported = getattr(protTsImport, protTsImport.OUTPUT_NAME, None)
        return tsImported

    @classmethod
    def _runImportTrMatrix(cls, inTsSet: SetOfTiltSeries) -> Optional[SetOfTiltSeries]:
        print(magentaStr("\n==> Importing the TS' transformation matrices with IMOD:"))
        protImportTrMatrix = cls.newProtocol(ProtImodImportTransformationMatrix,
                                             filesPath=cls.ds.getFile(DataSetRe4STATuto.tsPath.value),
                                             filesPattern=DataSetRe4STATuto.transformPattern.value,
                                             inputSetOfTiltSeries=inTsSet)
        cls.launchProtocol(protImportTrMatrix)
        outTsSet = getattr(protImportTrMatrix, OUTPUT_TILTSERIES_NAME, None)
        return outTsSet

    @classmethod
    def _runBinTs(cls, inTsSet: SetOfTiltSeries, binning: int = 2) -> Optional[SetOfTiltSeries]:
        print(magentaStr(f"\n==> Binning the tilt-series with IMOD (bin={binning}):"))
        protTSNormalization = cls.newProtocol(ProtImodTsNormalization,
                                              inputSetOfTiltSeries=inTsSet,
                                              binning=binning)
        cls.launchProtocol(protTSNormalization)
        outTsSet = getattr(protTSNormalization, OUTPUT_TILTSERIES_NAME, None)
        return outTsSet

    @classmethod
    def _runAssignTransformation(cls,
                                 fromTsSet: SetOfTiltSeries,
                                 toTsSet: SetOfTiltSeries,
                                 objLabel: str = 'assign transformation') \
            -> Type[ProtAssignTransformationMatrixTiltSeries]:

        print(magentaStr("\n==> Assigning transformation matrices:"))
        protAssign = cls.newProtocol(ProtAssignTransformationMatrixTiltSeries,
                                     getTMSetOfTiltSeries=fromTsSet,
                                     setTMSetOfTiltSeries=toTsSet)
        protAssign.setObjLabel(objLabel)
        cls.launchProtocol(protAssign)
        return protAssign

    def test_assignTransformation_sameSRate(self):
        """Test assigning transformation matrices between two sets of tilt series
        with the same sampling rate. The 'from' set has alignment (imported
        transformation matrices) and the 'to' set is a plain import without
        alignment. The output should have alignment assigned."""
        print(magentaStr("\n==> TEST: Assign transformation with the same sampling rate"))
        protAssign = self._runAssignTransformation(
            self.tsSetWithAlignment, self.tsSetNoAlignment,
            objLabel='assign TM same sRate')

        outputTsSet = getattr(protAssign, protAssign._possibleOutputs.tiltSeries.name, None)
        self.assertIsNotNone(outputTsSet, "No output tilt series set was generated.")

        tsIdList = (TS_03, TS_54)
        testAcqObjDict, expectedDimensionsDict, anglesCountDict = \
            DataSetRe4STATuto.genTestTsDicts(tsIdList=tsIdList)

        self.checkTiltSeries(outputTsSet,
                             expectedSetSize=2,
                             expectedSRate=DataSetRe4STATuto.unbinnedPixSize.value,
                             expectedDimensions=expectedDimensionsDict,
                             testAcqObj=testAcqObjDict,
                             anglesCount=anglesCountDict,
                             hasAlignment=True,
                             alignment=ALIGN_2D,
                             presentTsIds=[TS_03, TS_54])

    def test_assignTransformation_differentSRate(self):
        """Test assigning transformation matrices between two sets of tilt series
        with different sampling rates. The 'from' set has alignment at the unbinned
        sampling rate (1.35 A/pix), and the 'to' set is preprocessed with IMOD
        (bin 2 -> 2.7 A/pix), producing genuinely binned files with correct
        sampling rate and dimensions. Verifies that the protocol correctly scales
        the transformation matrix shifts by the sampling rate ratio
        (toSRate / fromSRate = 2.0)."""
        print(magentaStr("\n==> TEST: Assign transformation with different sampling rates"))
        unbinnedSRate = DataSetRe4STATuto.unbinnedPixSize.value  # 1.35
        binnedSRate = unbinnedSRate * self.binFactor  # 2.7

        # Verify sampling rates are genuinely different before running the protocol
        self.assertAlmostEqual(self.tsSetWithAlignment.getSamplingRate(), unbinnedSRate,
                               delta=0.01,
                               msg="'from' set sampling rate is not the expected unbinned value.")
        self.assertAlmostEqual(self.tsSetBinned.getSamplingRate(), binnedSRate,
                               delta=0.01,
                               msg="'to' set sampling rate is not the expected binned value.")
        self.assertNotAlmostEqual(self.tsSetWithAlignment.getSamplingRate(),
                                  self.tsSetBinned.getSamplingRate(),
                                  delta=0.01,
                                  msg="Sampling rates should differ between 'from' and 'to' sets.")

        protAssign = self._runAssignTransformation(
            self.tsSetWithAlignment, self.tsSetBinned,
            objLabel='assign TM diff sRate')

        outputTsSet = getattr(protAssign, protAssign._possibleOutputs.tiltSeries.name, None)
        self.assertIsNotNone(outputTsSet, "No output tilt series set was generated.")

        tsIdList = (TS_03, TS_54)
        testAcqObjDict, expectedDimensionsDict, anglesCountDict = \
            DataSetRe4STATuto.genTestTsDicts(tsIdList=tsIdList,
                                             binFactor=self.binFactor,
                                             isImod=True)

        self.checkTiltSeries(outputTsSet,
                             expectedSetSize=2,
                             expectedSRate=binnedSRate,
                             expectedDimensions=expectedDimensionsDict,
                             testAcqObj=testAcqObjDict,
                             anglesCount=anglesCountDict,
                             hasAlignment=True,
                             alignment=ALIGN_2D,
                             presentTsIds=[TS_03, TS_54])

        # Check that the matrix shifts scale were properly scaled
        self.checkTrMatrixShiftsScale(self.tsSetWithAlignment, outputTsSet)

    def test_assignTransformation_validate_noAlignment(self):
        """Test that the protocol's validation correctly reports errors when
        the 'from' set has no alignment (no transformation matrices).
        The protocol requires the 'from' set to have alignment, so validate()
        must return meaningful error messages without launching the protocol."""
        print(magentaStr("\n==> TEST: Validation - 'from' TS without alignment"))
        protAssign = self.newProtocol(ProtAssignTransformationMatrixTiltSeries,
                                      getTMSetOfTiltSeries=self.tsSetNoAlignment,
                                      setTMSetOfTiltSeries=self.tsSetNoAlignment)
        protAssign.setObjLabel('assign TM no alignment (validate)')

        # Validate directly — no protocol launch, no exception
        errors = protAssign.validate()
        self.assertGreater(len(errors), 0,
                           "Protocol should report validation errors when 'from' set "
                           "has no alignment.")
        errorMsg = '\n'.join(errors)
        self.assertIn("transformation matrix", errorMsg,
                      f"Validation error should mention missing transformation "
                      f"matrix. Got: {errorMsg}")


class TestAssignTransformationTsStreaming(SyntheticInputsTest):
    """Streaming contracts of the tilt-series alignment assignment generator.

    The generator runs on a real project with real Sets; only the step scheduling and the poll
    sleep are intercepted, so no external dataset is needed.
    """
    OUT_NAME = ProtAssignTransformationMatrixTiltSeries._possibleOutputs.tiltSeries.name

    def _newProtocol(self, tilts, toTilts=None, toClosed=True):
        prot = self.proj.newProtocol(ProtAssignTransformationMatrixTiltSeries)
        prot.getTMSetOfTiltSeries.copy(self._tsSet('from', tilts, aligned=True))
        prot.setTMSetOfTiltSeries.copy(self._tsSet('to', tilts if toTilts is None else toTilts, closed=toClosed))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        return prot

    def _runAssignGenerator(self, prot, onPoll=None):
        """The tsIds the generator scheduled, and whether it closed the output."""
        scheduled, closed = self._runGenerator(prot, protocol_assignTransformationTS, 'assignTrMatStep',
                                               'closeOutputSetsStep', onPoll=onPoll)
        return [args[0] for args in scheduled], closed

    def _published(self, prot):
        return self._tsContents(getattr(prot, self.OUT_NAME, None))

    def testAnEmptyAlignmentInputIsReportedWithoutBreakingTheValidation(self):
        # e.g. a workflow whose protocol giving the alignment could not be imported
        prot = self.proj.newProtocol(ProtAssignTransformationMatrixTiltSeries)
        prot.setTMSetOfTiltSeries.copy(self._tsSet('to', {'TS_01': 3}))
        errors = prot.validate()
        self.assertTrue(any('Tilt-series from which to take the alignment' in error for error in errors), errors)
        self.assertFalse(any('NoneType' in error for error in errors), errors)

    def testContinueDoesNotAssignAPublishedTiltSeriesAgain(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3})
        self._runAssignGenerator(prot)
        func, args = self.workSteps[0]
        func(*args)

        # What Continue rebuilds: the same run with every in-memory state lost.
        prot.tsIdsReadFrom, prot.tsIdsReadTo = [], []
        scheduled, closed = self._runAssignGenerator(prot)

        self.assertEqual(scheduled, ['TS_02'])
        self.assertTrue(closed)

    def testAnEmptyTiltSeriesDoesNotKeepTheRunPolling(self):
        # TS_02 has no tilt images in the target set: there is nothing to assign to it
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3}, toTilts={'TS_01': 3, 'TS_02': 0})

        scheduled, closed = self._runAssignGenerator(prot)

        self.assertEqual(scheduled, ['TS_01'])
        self.assertTrue(closed, "Both inputs are closed and nothing else can be assigned: the output must be closed.")

    def testAFailedAssignmentPublishesNoPartialTiltSeries(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3})
        self._runAssignGenerator(prot)
        realUpdate, views = prot.updateTiTrMatrix, []

        def failOnSecondViewOfTs01(ti):
            views.append(ti.getTsId())
            if ti.getTsId() == 'TS_01' and views.count('TS_01') == 2:
                raise ValueError('The alignment of this view cannot be scaled')
            realUpdate(ti)

        # The second view of TS_01 fails: its assignment breaks half way through
        with mock.patch.object(prot, 'updateTiTrMatrix', side_effect=failOnSecondViewOfTs01):
            self._runWorkSteps()

        self.assertEqual(self._published(prot), {'TS_02': len(ANGLES)},
                         "A tilt series whose assignment failed must stay unpublished, so Continue assigns it again.")

    def testAnAssignmentStepRunsFromItsPersistedArguments(self):
        prot = self._newProtocol({'TS_01': 3})
        self._runAssignGenerator(prot)
        func, args = self.workSteps[0]

        # Continue only has what the step stored, not the objects it was created with
        persisted = json.loads(FunctionStep(func, func.__name__, *args).argsStr.get())
        func(*persisted)

        self.assertEqual(self._published(prot), {'TS_01': len(ANGLES)},
                         "The step could not assign anything from its persisted arguments: %s" % persisted)
        ts = getattr(prot, self.OUT_NAME).getFirstItem()
        self.assertEqual([ti.getTransform().getShifts()[:2] for ti in ts.iterItems(orderBy='id')], [(2.0, 4.0)] * len(ANGLES))

    def testAFailedRunStopsTheGeneratorWithoutClosingTheOutput(self):
        prot = self._newProtocol({'TS_01': 3})
        prot.setStatus(cons.STATUS_FAILED)

        scheduled, closed = self._runAssignGenerator(prot)

        self.assertEqual(scheduled, [], "The executor is already joining the generator: it must not schedule more work.")
        self.assertFalse(closed)

    def testPollingOnlyReadsTheTiltSeriesItHasNotSeen(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3}, toTilts={'TS_01': 3}, toClosed=False)
        patchFrom, readFrom = countReads(prot.getInTsSetFrom())
        patchTo, readTo = countReads(prot.getInTsSetTo())

        def produce(polls):
            if polls == 4:  # TS_02 reaches the target set after a few idle polls and its producer closes
                self._appendTs('to', {'TS_02': 3})

        with patchFrom, patchTo:
            scheduled, closed = self._runAssignGenerator(prot, onPoll=produce)

        self.assertEqual(sorted(scheduled), ['TS_01', 'TS_02'])
        self.assertTrue(closed)
        self.assertEqual((sorted(readFrom), sorted(readTo)), ([1, 2], [1, 2]),
                         "Every poll re-read the whole inputs instead of only the tilt series not seen yet.")

    def testATiltSeriesVisibleAfterLaterOnesIsStillAssigned(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3}, toClosed=False)
        # In the target set, TS_01 (id 1) becomes visible only after TS_02 (id 2) was seen
        patchTo, readTo = countReads(prot.getInTsSetTo(), hideOnce=[1])

        def close(polls):
            if polls == 1:
                self._appendTs('to', {})

        with patchTo:
            scheduled, closed = self._runAssignGenerator(prot, onPoll=close)

        self.assertEqual(sorted(scheduled), ['TS_01', 'TS_02'], "The late tilt series was never assigned.")
        self.assertTrue(closed)

    def testAClosedInputIsWaitedForUntilAllItsItemsAreVisible(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3})
        # The producer closed declaring two tilt series, but TS_02 becomes visible two polls later
        with HiddenItems(prot.getInTsSetTo(), [2]) as hidden:
            scheduled, closed = self._runAssignGenerator(prot, onPoll=lambda polls: polls == 2 and hidden.show())

        self.assertEqual(sorted(scheduled), ['TS_01', 'TS_02'], "The output was closed before TS_02 was visible.")
        self.assertTrue(closed)

    def testAClosedInputThatNeverShowsAllItsItemsFails(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3})

        with HiddenItems(prot.getInTsSetTo(), [2]):
            with self.assertRaisesRegex(RuntimeError, 'not coming', msg="TS_02 was silently left out."):
                self._runAssignGenerator(prot)
