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
from typing import Iterable, Set as PySet

import pyworkflow.protocol.constants as cons
from pyworkflow.object import Set

# How many polls a closed producer may keep showing exactly the same incomplete view before the protocol
# gives up on it
TERMINAL_STALL_POLLS = 10
# Ids per filtered read
ID_BATCH_SIZE = 500


def iterItemsByIds(inSet, ids: Iterable[int], batchSize: int = ID_BATCH_SIZE):
    """The items of inSet behind ids, read in batches with an id list filter.

    A Set that cannot filter by id lists (NotImplementedError) gives them one by one instead, so the
    callers never fall back to reading the whole Set. The items handed over may be reused: callers keep clones.
    """
    ids = sorted(set(ids))
    for start in range(0, len(ids), batchSize):
        batch = ids[start:start + batchSize]
        # Handed over as they are read, never kept in a list: iterating may reuse one object for every row
        try:
            # Some Sets refuse the filter when called, others on the first read
            items = iter(inSet.iterItems(where='id IN (%s)' % ','.join(str(objId) for objId in batch)))
            first = next(items)
        except StopIteration:
            continue
        except NotImplementedError:
            for objId in batch:
                item = inSet[objId]
                if item is not None:
                    yield item
            continue
        yield first
        yield from items


class TerminalCheck:
    """Whether a closed producer has made visible every item it declares.

    A producer can close while some of its rows are not visible yet: closing the output then would leave
    them out for good. When the declared and the visible counts stay exactly the same poll after poll, the
    rows are not coming, and waiting would leave the run RUNNING forever: say what is missing and fail.
    """

    def __init__(self):
        self.signature = None
        self.polls = 0

    def isComplete(self, declared: int, visible: int, inputName: str = 'input') -> bool:
        if visible >= declared:
            self.signature, self.polls = None, 0
            return True
        signature = (declared, visible)
        self.polls = self.polls + 1 if signature == self.signature else 1
        self.signature = signature
        if self.polls >= TERMINAL_STALL_POLLS:
            raise RuntimeError(f'The {inputName} closed declaring {declared} items but only {visible} are visible, '
                               f'and that has not changed in {self.polls} polls. Refusing to wait for items that '
                               f'are not coming.')
        return False


def itemSize(item) -> int:
    """Number of images of an input item: tilt images for a tilt series; an item that is not a Set
    (e.g. a tomogram) is one image."""
    return item.getSize() if isinstance(item, Set) else 1


class TsInputCursor:
    """Where the discovery of one input Set of items identified by tsId (tilt series, tomograms...) is.

    watermark: highest id read. seenIds: every id read.
    pending: {tsId: (id, itemSize)} of the items read but not consumed yet.
    """

    def __init__(self):
        self.watermark = 0
        self.seenIds = set()
        self.pending = {}
        self.terminal = TerminalCheck()


class TomoStreamingBase:
    """Shared helpers for the streaming protocols of this plugin."""

    def _streamingMustStop(self) -> bool:
        """True when the generator has to leave its polling loop.

        Once a run is FAILED or ABORTED the executor joins every thread it started, the steps
        generator among them: a generator that keeps polling is never joined and the run hangs.
        """
        status = getattr(self, 'status', None)
        value = status.get() if hasattr(status, 'get') else status
        return value in (cons.STATUS_FAILED, cons.STATUS_ABORTED)

    def _discoverTs(self, inSet, cursor: TsInputCursor, doneTsIds: PySet[str], producerClosed: bool) -> bool:
        """Add to cursor.pending the tilt series (or other items with a tsId) not read yet, skipping the ones
        in doneTsIds.

        A poll reads above the watermark only, so it costs what arrived and not the whole history. A producer
        working in parallel publishes its ids out of order: whenever the input declares more items than were
        seen, the ids are listed and the ones visible below the watermark are recovered, open producer or not.

        :return: whether the input is complete: its producer is closed and all it declares has been seen.
        """
        self._registerTs(inSet.iterItems(where='id > %d' % cursor.watermark), cursor, doneTsIds)
        if len(cursor.seenIds) < inSet.getSize():
            lateIds = set(inSet.getUniqueValues('id')) - cursor.seenIds
            self._registerTs(iterItemsByIds(inSet, lateIds), cursor, doneTsIds)
        if not producerClosed:
            return False
        return cursor.terminal.isComplete(inSet.getSize(), len(cursor.seenIds), inSet.getObjLabel() or 'input')

    @staticmethod
    def _registerTs(tsIter: Iterable, cursor: TsInputCursor, doneTsIds: PySet[str]) -> None:
        for ts in tsIter:
            objId = ts.getObjId()
            cursor.seenIds.add(objId)
            cursor.watermark = max(cursor.watermark, objId)
            if ts.getTsId() not in doneTsIds:
                cursor.pending[ts.getTsId()] = (objId, itemSize(ts))

    @staticmethod
    def _refreshEmptyPendingTs(inSet, cursor: TsInputCursor) -> None:
        """Read again only the pending tilt series that had no tilt images yet: they may have got them since."""
        emptyIds = [objId for objId, size in cursor.pending.values() if size == 0]
        for ts in iterItemsByIds(inSet, emptyIds):
            cursor.pending[ts.getTsId()] = (ts.getObjId(), itemSize(ts))
