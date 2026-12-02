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
"""Small synthetic inputs to test protocol steps on a real project, without external datasets."""
import os
from os.path import join
from unittest import mock

import mrcfile
import numpy as np

from pwem.objects import Transform
from pwem.protocols import EMProtocol
from pyworkflow.object import Pointer, Set
from pyworkflow.tests import BaseTest, setupTestProject

from tomo.objects import SetOfTiltSeries, TiltSeries, TiltImage, TomoAcquisition

ANGLES = (-30, 0, 30)
# A real hang cannot be asserted on, so streaming generators run with a capped polling:
# reaching the cap is the failure signal.
MAX_POLLS = 20


class PollCap:
    """Stands for the poll sleep of a streaming generator: counts polls, fails past MAX_POLLS and
    lets the test act (e.g. produce new input) after a given poll."""

    def __init__(self, onPoll=None):
        self.polls = 0
        self.onPoll = onPoll

    def __call__(self, seconds):
        self.polls += 1
        if self.polls > MAX_POLLS:
            raise AssertionError("The generator polled %d times without leaving its loop." % self.polls)
        if self.onPoll:
            self.onPoll(self.polls)


def countReads(inputSet, hideOnce=()):
    """Patch inputSet.iterItems to record the ids every read returns; hideOnce ids are missing from the
    first read only, as rows that become visible late. Returns (patch, list of the ids read)."""
    read, calls = [], []
    realIter = inputSet.iterItems

    def countingIter(*args, **kwargs):
        hidden = set(hideOnce) if not calls else set()
        calls.append(1)
        for item in realIter(*args, **kwargs):
            if item.getObjId() not in hidden:
                read.append(item.getObjId())
                yield item
    return mock.patch.object(inputSet, 'iterItems', side_effect=countingIter), read


class HiddenItems:
    """Rows a producer declares but that are not visible yet: hidden from every read and id listing of inputSet
    until show() is called."""

    def __init__(self, inputSet, ids):
        self.ids = set(ids)
        realIter, realValues = inputSet.iterItems, inputSet.getUniqueValues

        def iterItems(*args, **kwargs):
            for item in realIter(*args, **kwargs):
                if item.getObjId() not in self.ids:
                    yield item

        def getUniqueValues(attributes, *args, **kwargs):
            values = realValues(attributes, *args, **kwargs)
            return [value for value in values if value not in self.ids] if attributes == 'id' else values

        self._patches = [mock.patch.object(inputSet, 'iterItems', side_effect=iterItems),
                         mock.patch.object(inputSet, 'getUniqueValues', side_effect=getUniqueValues)]

    def show(self):
        self.ids = set()

    def __enter__(self):
        for patch in self._patches:
            patch.__enter__()
        return self

    def __exit__(self, *exc):
        for patch in reversed(self._patches):
            patch.__exit__(*exc)


class SyntheticInputsTest(BaseTest):
    """A test whose inputs are tiny Sets published by stored runs of its own project."""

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

    def _publish(self, outputSet) -> Pointer:
        """Make outputSet the output of a stored run, so protocols can point to it."""
        producer = self.proj.newProtocol(EMProtocol)
        self.proj.saveProtocol(producer)
        producer._defineOutputs(outputSet=outputSet)
        producer._store()
        return Pointer(producer, extended='outputSet')

    def _newSetFile(self, name: str) -> str:
        setFn = join(self.dataDir, '%s.db' % name)
        if os.path.exists(setFn):
            os.remove(setFn)  # Left by a previous run of the test
        return setFn

    def _tsSet(self, name: str, tilts: dict, enabled: dict = None, aligned: bool = False,
               closed: bool = True) -> Pointer:
        """Published Set of tilt series with real stacks of noise.

        :param tilts: {tsId: number of tilt images}, 0 for an empty tilt series.
        :param enabled: {tsId: [enabled flag of each tilt image]}, all enabled when missing.
        :param aligned: give every tilt image a transformation matrix, shifted by (2, 4).
        :param closed: close the stream; when open, _appendTs can add more tilt series later.
        """
        acq = TomoAcquisition(voltage=300, sphericalAberration=2.7, amplitudeContrast=0.1, magnification=50000)
        acq.setTiltAxisAngle(85.0)
        acq.setAccumDose(3.0)
        acq.setDoseInitial(0.0)
        tsSet = SetOfTiltSeries(filename=self._newSetFile(name))
        tsSet.setSamplingRate(1.0)
        setAcq = acq.clone()
        setAcq.setAngleMin(min(ANGLES))
        setAcq.setAngleMax(max(ANGLES))
        tsSet.setAcquisition(setAcq)
        self._tsSets = getattr(self, '_tsSets', {})
        self._tsSets[name] = (tsSet, acq, aligned)
        self._appendTs(name, tilts, enabled=enabled, close=closed)
        return self._publish(tsSet)

    def _appendTs(self, name: str, tilts: dict, enabled: dict = None, close: bool = True) -> None:
        """Add tilt series to the Set created by _tsSet(name), as its producer would, and set its stream."""
        tsSet, acq, aligned = self._tsSets[name]
        rng = np.random.default_rng(7)
        tsSet.enableAppend()
        for tsId, nTilts in tilts.items():
            stackFn = join(self.dataDir, '%s_%s.mrcs' % (name, tsId))
            with mrcfile.new(stackFn, overwrite=True) as mrc:
                mrc.set_data(rng.normal(100, 10, (max(nTilts, 1), 16, 16)).astype(np.float32))
            ts = TiltSeries(tsId=tsId)
            ts.setSamplingRate(1.0)
            tsAcq = acq.clone()
            if nTilts:
                tsAcq.setAngleMin(min(ANGLES[:nTilts]))
                tsAcq.setAngleMax(max(ANGLES[:nTilts]))
            ts.setAcquisition(tsAcq)
            tsSet.append(ts)
            flags = (enabled or {}).get(tsId, [True] * nTilts)
            for acqOrder, angle in enumerate(ANGLES[:nTilts], start=1):
                ti = TiltImage(location=(acqOrder, stackFn), tiltAngle=angle, acquisitionOrder=acqOrder)
                ti.setSamplingRate(1.0)
                tiAcq = acq.clone()
                tiAcq.setAccumDose(3.0 * acqOrder)  # Each view keeps its own dose
                ti.setAcquisition(tiAcq)
                ti.setEnabled(flags[acqOrder - 1])
                if aligned:
                    transform = Transform()
                    transform.setMatrix(np.array([[1, 0, 2], [0, 1, 4], [0, 0, 1]], dtype=float))
                    ti.setTransform(transform)
                ts.append(ti)
            ts.write()
            tsSet.update(ts)
        tsSet.setStreamState(Set.STREAM_CLOSED if close else Set.STREAM_OPEN)
        tsSet.write()

    @staticmethod
    def _tsContents(outTsSet) -> dict:
        """{tsId: number of tilt images} of a Set of tilt series, empty when there is no Set."""
        return {ts.getTsId(): len(ts) for ts in outTsSet} if outTsSet else {}

    def _volumeSet(self, name: str, setClass, itemClass, shapes: dict, value: float = 1.0,
                   closed: bool = True) -> Pointer:
        """Published Set of volumes (e.g. tomograms or masks) with real files; shapes is {tsId: (z, y, x)}.

        :param closed: close the stream; when open, _appendVolumes can add more volumes later.
        """
        volumes = setClass(filename=self._newSetFile(name))
        volumes.setSamplingRate(1.0)
        self._volumeSets = getattr(self, '_volumeSets', {})
        self._volumeSets[name] = (volumes, itemClass, value)
        self._appendVolumes(name, shapes, close=closed)
        return self._publish(volumes)

    def _appendVolumes(self, name: str, shapes: dict, close: bool = True) -> None:
        """Add volumes to the Set created by _volumeSet(name), as its producer would, and set its stream."""
        volumes, itemClass, value = self._volumeSets[name]
        # The consumer under test may share this object and have re-read it: append through a fresh mapper
        volumes.close()
        volumes.enableAppend()
        for tsId, shape in shapes.items():
            volumeFn = join(self.dataDir, '%s_%s.mrc' % (name, tsId))
            with mrcfile.new(volumeFn, overwrite=True) as mrc:
                mrc.set_data(np.full(shape, value, dtype=np.float32))
            volume = itemClass(location=volumeFn)
            volume.setTsId(tsId)
            volume.setSamplingRate(1.0)
            volumes.append(volume)
        volumes.setStreamState(Set.STREAM_CLOSED if close else Set.STREAM_OPEN)
        volumes.write()

    def _runGenerator(self, prot, protocolModule, workStep: str, closeStep: str, onPoll=None):
        """Run the streaming generator of prot with its scheduling and poll sleep intercepted.

        :return: ([args of every workStep scheduled], whether closeStep was scheduled); the scheduled
            work steps are also kept in self.workSteps as (function, args), ready to be executed.
        """
        self.workSteps, closed = [], []

        def insert(func, *args, **kwargs):
            if func.__name__ == workStep:
                self.workSteps.append((func, args))
            elif func.__name__ == closeStep:
                closed.append(True)
            return len(self.workSteps) + len(closed)

        with mock.patch.object(prot, '_insertFunctionStep', side_effect=insert), \
                mock.patch.object(protocolModule.time, 'sleep', PollCap(onPoll)):
            prot.stepsGeneratorStep()
        return [args for _, args in self.workSteps], bool(closed)

    def _runWorkSteps(self):
        for func, args in self.workSteps:
            func(*args)  # Per item failures are logged and skipped, never raised
