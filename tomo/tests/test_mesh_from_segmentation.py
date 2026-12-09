# **************************************************************************
# *
# * Authors:     Alberto García Mena (alberto.garcia@cnb.csic.es)
# *# *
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

from pyworkflow.tests import BaseTest, setupTestProject
from . import DataSet

from tomo.objects import SetOfTomograms, SetOfTomoMasks, Tomogram, TomoMask
from tomo.tests.protocol_test_utils import SyntheticInputsTest

from tomo.protocols.protocol_mesh_from_segmentation import ProtMeshFromSegmentation
from tomo.protocols.protocol_import_tomograms import ProtImportTomograms, OUTPUT_NAME
from tomo.protocols.protocol_import_tomomasks import ProtImportTomomasks


class TestMeshFromSegmentation(BaseTest):

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.inputDataSet = DataSet.getDataSet('tomoMask')
        #cls.pattern = '*.mrc'

    def testCreateMesh(self):
        # Import tomograms
        protTomograms = self.newProtocol(ProtImportTomograms,
                                         objLabel='Import tomograms',
                                         filesPath=self.inputDataSet.getPath(),
                                         filesPattern='*.mrc',
                                         samplingRate=20)
        self.launchProtocol(protTomograms)
        outputTomograms = getattr(protTomograms, OUTPUT_NAME, None)
        self.assertIsNotNone(outputTomograms, "There was a problem with tomogram output")

        # Import tomoMask
        protTomoMask = self.newProtocol(ProtImportTomomasks,
                                        objLabel='Import tomoMaks',
                                        inputTomos=outputTomograms,
                                        filesPath=self.inputDataSet.getPath(),
                                        filesPattern='vTomo*_flt.mrc')
        self.launchProtocol(protTomoMask)
        outputTomoMasks = getattr(protTomoMask, protTomoMask._possibleOutputs.tomomasks.name, None)
        self.assertIsNotNone(outputTomoMasks, 'tomoMasks not imported')

        # Create Mesh
        protMesh = self.newProtocol(ProtMeshFromSegmentation,
                                    objLabel='mesh fromsegmentation',
                                    inputMasks=outputTomoMasks,
                                    inputTomograms=outputTomograms,
                                    lowLimit=0.1,
                                    highLimit=1.0,
                                    density=5)

        self.launchProtocol(protMesh)
        self.assertSetSize(getattr(protMesh, ProtMeshFromSegmentation._OUTPUT_NAME), size=3892,
                           msg='mesh from segmentation failed')


class TestMeshFromSegmentationSteps(SyntheticInputsTest):
    """Which tilt series get a mesh, when the output may be closed, and what Continue keeps."""

    def _newProtocol(self, maskTsIds, tomoTsIds):
        prot = self.proj.newProtocol(ProtMeshFromSegmentation, numberOfThreads=3, applySkeletonization=False,
                                     density=50.0)
        prot.inputMasks.copy(self._volumeSet('masks', SetOfTomoMasks, TomoMask, {t: (8, 8, 8) for t in maskTsIds}))
        prot.inputTomograms.copy(self._volumeSet('tomograms', SetOfTomograms, Tomogram,
                                                 {t: (8, 8, 8) for t in tomoTsIds}))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        return prot

    def testOnlyTiltSeriesWithMaskAndTomogramAreProcessed(self):
        prot = self._newProtocol(['TS_01', 'TS_02'], ['TS_01'])

        prot._initialize()

        self.assertEqual(sorted(prot.masks), ['TS_01'], "TS_02 has no tomogram to build its mesh on.")
        self.assertEqual(sorted(prot.tomos), ['TS_01'])

    def testTheOutputIsClosedOnlyAfterEveryTiltSeriesIsProcessed(self):
        prot = self._newProtocol(['TS_01', 'TS_02'], ['TS_01', 'TS_02'])

        prot._insertAllSteps()

        processIds = {str(step.getIndex()) for step in prot._steps if step.funcName.get() == 'processTomogramStep'}
        closeStep = prot._steps[-1]
        self.assertEqual(closeStep.funcName.get(), 'closeOutputSet')
        self.assertEqual({str(p) for p in closeStep.getPrerequisites()}, processIds,
                         "With several threads the output could be closed while meshes are still being built.")

    def testContinueKeepsEveryMeshApart(self):
        prot = self._newProtocol(['TS_01', 'TS_02'], ['TS_01', 'TS_02'])
        prot._initialize()
        prot.processTomogramStep('TS_01')
        meshes = getattr(prot, prot._possibleOutputs.meshes.name)
        ts01Points = len(meshes)

        # What Continue rebuilds: the same run with every in-memory state lost, and the TS_01 step run again
        prot._initialize()
        prot.processTomogramStep('TS_01')
        prot.processTomogramStep('TS_02')

        groups = {}
        for point in meshes.iterCoordinates():
            groups.setdefault(point.getTomoId(), set()).add(point.getGroupId())
        self.assertEqual(sum(1 for p in meshes.iterCoordinates() if p.getTomoId() == 'TS_01'), ts01Points,
                         "The mesh of TS_01 was built twice.")
        self.assertFalse(groups['TS_01'] & groups['TS_02'], "Meshes of different tomograms share a group id: %s" % groups)
