# **************************************************************************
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
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
import os
from os.path import join

from pwem.protocols import EMProtocol
from pyworkflow.object import Pointer, Set
from pyworkflow.tests import BaseTest, setupTestProject

from tomo.objects import SetOfTiltSeries, TiltSeries, TomoAcquisition
from tomo.protocols.protocol_ts_import_coordinates import ProtImportTiltSeriesCoordinates, OUTPUT_TS_COORDINATES_NAME


class TestImportTsCoordinatesFromTxt(BaseTest):
    """Each tilt series takes the coordinates of its own file, and only of it."""

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)

    def setUp(self):
        self.dataDir = self.getOutputPath(self._testMethodName)
        os.makedirs(self.dataDir, exist_ok=True)
        # Runs resolve their paths from the project folder, as when launched
        cwd = os.getcwd()
        os.chdir(self.proj.getPath())
        self.addCleanup(os.chdir, cwd)

    def _tsSet(self, tsIds):
        setFn = join(self.dataDir, 'tilt_series.db')
        if os.path.exists(setFn):
            os.remove(setFn)  # Left by a previous run of the test
        tsSet = SetOfTiltSeries(filename=setFn)
        tsSet.setSamplingRate(1.0)
        tsSet.setAcquisition(TomoAcquisition(voltage=300, sphericalAberration=2.7, amplitudeContrast=0.1,
                                             magnification=50000))
        for tsId in tsIds:
            ts = TiltSeries(tsId=tsId)
            ts.setSamplingRate(1.0)
            tsSet.append(ts)
        tsSet.setStreamState(Set.STREAM_CLOSED)
        tsSet.write()
        producer = self.proj.newProtocol(EMProtocol)
        self.proj.saveProtocol(producer)
        producer._defineOutputs(outputTiltSeries=tsSet)
        producer._store()
        return Pointer(producer, extended='outputTiltSeries')

    def _writeCoords(self, tsId, coords):
        with open(join(self.dataDir, '%s.txt' % tsId), 'w') as f:
            f.write('\n'.join('%d %d %d %d' % (i, x, y, z) for i, (x, y, z) in enumerate(coords, start=1)))

    def testATiltSeriesWithoutFileGetsNoCoordinates(self):
        # TS_1 has no file: TS_10's must not be taken for it, though it contains 'TS_1'
        self._writeCoords('TS_10', [(10, 20, 30), (11, 21, 31)])
        prot = self.proj.newProtocol(ProtImportTiltSeriesCoordinates, filesPath=self.dataDir, filesPattern='*.txt',
                                     importFrom=0)
        prot.inputSetOfTiltSeries.copy(self._tsSet(['TS_1', 'TS_10']))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        # The steps exactly as a run inserts and executes them
        prot._insertAllSteps()
        for step in prot._steps:
            step._run()

        coords = getattr(prot, OUTPUT_TS_COORDINATES_NAME)
        tsIds = sorted(coord.getTsId() for coord in coords)
        self.assertEqual(tsIds, ['TS_10', 'TS_10'], "Coordinates were imported from the file of another tilt series.")
