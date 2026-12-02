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
from tomo.objects import SetOfTomograms, Tomogram, SetOfTiltSeriesCoordinates, TiltSeriesCoordinate
from tomo.protocols.protocol_ts_convert_coords3d import ProtTsConvertCoordinates3d
from tomo.tests.protocol_test_utils import SyntheticInputsTest


class TestTsConvertCoordinates3dSteps(SyntheticInputsTest):
    """The conversion can run again, as Continue does after a crash, without duplicating coordinates."""

    def _tsCoordinates(self, tsId, positions):
        coords = SetOfTiltSeriesCoordinates(filename=self._newSetFile('ts_coordinates'))
        for x, y, z in positions:
            coord = TiltSeriesCoordinate()
            coord.setTsId(tsId)
            coord.setPosition(x, y, z, sampling_rate=1.0)
            coords.append(coord)
        coords.write()
        return self._publish(coords)

    def testARepeatedConversionDoesNotDuplicateCoordinates(self):
        prot = self.proj.newProtocol(ProtTsConvertCoordinates3d)
        prot.inputSetOfCoordinates.copy(self._tsCoordinates('TS_01', [(1, 2, 3), (4, 5, 6)]))
        prot.inputSetOfTomograms.copy(self._volumeSet('tomograms', SetOfTomograms, Tomogram, {'TS_01': (8, 8, 8)}))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()

        # The step published and is run again (it was not marked as finished before a crash)
        prot.convertCoordinates()
        prot.convertCoordinates()

        self.assertEqual(len(prot.outputSetOfCoordinates3D), 2)
