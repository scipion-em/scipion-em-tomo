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
from os.path import join

import mrcfile
import numpy as np

from tomo import constants as const
from tomo.objects import SetOfTomograms, Tomogram, SetOfCoordinates3D, Coordinate3D, SetOfTomoMasks
from tomo.protocols.protocol_mask_coordinates import ProtMaskCoordinates, COORDINATES
from tomo.tests.protocol_test_utils import SyntheticInputsTest


class TestMaskCoordinatesSteps(SyntheticInputsTest):
    """A filtering step can run again, as Continue does after a crash, without duplicating coordinates."""

    def _tomograms(self, tsIds):
        tomos = SetOfTomograms(filename=self._newSetFile('tomograms'))
        tomos.setSamplingRate(1.0)
        for tsId in tsIds:
            tomoFn = join(self.dataDir, '%s.mrc' % tsId)
            with mrcfile.new(tomoFn, overwrite=True) as mrc:
                mrc.set_data(np.zeros((8, 8, 8), dtype=np.float32))
            tomo = Tomogram(location=tomoFn)
            tomo.setTsId(tsId)
            tomo.setSamplingRate(1.0)
            tomos.append(tomo)
        tomos.write()
        return tomos, self._publish(tomos)

    def _coordinates(self, tomos, positions):
        coords = SetOfCoordinates3D(filename=self._newSetFile('coordinates'))
        coords.setSamplingRate(1.0)
        coords.setBoxSize(4)
        coords.setPrecedents(tomos)
        for tomo in tomos:
            for x, y, z in positions:
                coord = Coordinate3D()
                coord.setVolume(tomo)
                coord.setPosition(x, y, z, const.BOTTOM_LEFT_CORNER)
                coords.append(coord)
        coords.write()
        return self._publish(coords)

    def testARepeatedFilteringStepDoesNotDuplicateCoordinates(self):
        tomos, tomosPointer = self._tomograms(['TS_01'])
        masks = SetOfTomoMasks(filename=self._newSetFile('masks'))
        masks.write()
        prot = self.proj.newProtocol(ProtMaskCoordinates, excludeUnsegmented=False)
        prot.inputCoordinates.copy(self._coordinates(tomos, [(1, 2, 3), (4, 5, 6)]))
        prot.inputSegmentations.copy(self._publish(masks))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        prot.createOutputStep()

        # The step published and is run again (it was not marked as finished before a crash)
        prot.filterTomogramCoordinatesStep('TS_01')
        prot.filterTomogramCoordinatesStep('TS_01')
        prot.closeOuputStep()

        outCoords = getattr(prot, COORDINATES)
        self.assertEqual(sorted(c.getPosition(const.BOTTOM_LEFT_CORNER) for c in outCoords.iterCoordinates()),
                         [(1, 2, 3), (4, 5, 6)])
