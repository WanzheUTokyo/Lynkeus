"""Reference coordinates of the atlas: major classes, units, readout directions and state sentences."""
from __future__ import annotations

from pathlib import Path

import numpy as np

LAYERS = ("class", "fine_type", "subgroup")
LEVELS = ("low", "moderate", "high")


def unit(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float32)
    return x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1e-12)


class Reference:
    """What a cell representation is read against.

    classes            the 19 major classes of the anterior and posterior segments, with display names, segments and colours
    units              the 367 units of the atlas: 19 major classes, 126 published fine types and 222 reproducible subgroups;
                       `unit_layers` names the layer of each, `unit_classes` its major class
    centroids          mean representation of every unit in the reference donors (unit length)
    identity_axes      direction of every unit against the other units of its major class
    class_axes         direction of every major class against the other classes
    region_axes        regional direction of every major class: macula against periphery in the posterior segment,
                       juxtacanalicular tissue against beam cells of the trabecular meshwork in the anterior segment
    state_axes         state direction of every major class, the programme named in `state_axis_programs` (NaN where none)
    programs           the 19 functional programmes scored by the programme head
    state_text         representations of the low, moderate and high sentence of the 17 programmes that have sentences, for
                       every major class, in the phrasing that took no part in pretraining
    state_licensed     which programme is read in which major class (57 class-programme combinations)
    state_readouts     per programme: "sentence" (difference of two sentence similarities) or "head" (programme head)
    """

    def __init__(self, folder: str | Path):
        self.folder, self._cells = Path(folder), None
        with np.load(self.folder / "reference.npz", allow_pickle=False) as z:
            def text(key: str) -> list[str]:
                return [str(s) for s in z[key]]

            self.classes = text("classes")
            self.class_labels = dict(zip(self.classes, text("class_labels")))
            self.segments = dict(zip(self.classes, text("class_segments")))
            self.colors = dict(zip(self.classes, text("class_colors")))
            self.units = text("units")
            self.unit_layers = np.array(text("unit_layers"), dtype=object)
            self.unit_classes = z["unit_classes"].astype(np.int64)
            self.unit_names = np.array(text("unit_names"), dtype=object)
            self.unit_labels = dict(zip(self.units, text("unit_labels")))
            self.centroids = unit(z["centroids"])
            self.identity_axes = z["identity_axes"].astype(np.float64)
            self.class_axes = z["class_axes"].astype(np.float64)
            self.region_axes = z["region_axes"].astype(np.float64)
            self.state_axes = z["state_axes"].astype(np.float64)
            self.state_axis_programs = dict(zip(self.classes, text("state_axis_programs")))
            self.programs = text("programs")
            self.program_labels = dict(zip(self.programs, text("program_labels")))
            self.state_text = z["state_text"].astype(np.float32)
            self.state_licensed = z["state_licensed"].astype(bool)
            self.state_baseline = z["state_baseline"].astype(np.int64)
            self.state_readouts = dict(zip(self.programs, text("state_readouts")))
        self.state_programs = self.programs[:self.state_text.shape[1]]
        self._class = {name: i for i, name in enumerate(self.classes)}
        self._unit = {name: i for i, name in enumerate(self.units)}
        self._members = {(c, layer): np.flatnonzero((self.unit_classes == c) & (self.unit_layers == layer))
                         for c in range(len(self.classes)) for layer in LAYERS}
        self.class_units = np.array([self._members[c, "class"][0] for c in range(len(self.classes))])
        high = self.state_text[:, :, 2]
        baseline = np.take_along_axis(self.state_text, self.state_baseline[:, :, None, None], axis=2)[:, :, 0]
        self.state_directions = (high - baseline).astype(np.float64)

    # ------------------------------------------------------------------ identity
    def class_index(self, names) -> np.ndarray:
        """Position of every major class name in `classes`, -1 for a name that is not one of them."""
        return np.array([self._class.get(str(n), -1) for n in names], dtype=np.int64)

    def unit_index(self, names) -> np.ndarray:
        return np.array([self._unit.get(str(n), -1) for n in names], dtype=np.int64)

    def annotate(self, embedding: np.ndarray, major_class=None) -> dict[str, np.ndarray]:
        """Nearest centroid of every cell.

        The fine type is the most similar of the 126 fine-type centroids, the major class is the class of that fine type, and
        the subgroup is the most similar subgroup centroid of that class.  With `major_class` (one name per cell) the fine type
        is looked for among the fine types of the given class.  Returns the unit id of every cell on the three layers, the
        cosine similarity to the chosen fine type and its margin over the most similar fine type of another class.
        """
        z = unit(embedding)
        fine = np.flatnonzero(self.unit_layers == "fine_type")
        of_class = self.unit_classes[fine]
        s = z @ self.centroids[fine].T
        if major_class is None:
            best = s.argmax(axis=1)
            c = of_class[best]
        else:
            c = self.class_index(major_class)
            if (c < 0).any():
                raise KeyError("major_class holds a name that is not a major class of the atlas")
            best = np.where(of_class[None, :] == c[:, None], s, -np.inf).argmax(axis=1)
        similarity = s[np.arange(len(z)), best]
        margin = similarity - np.where(of_class[None, :] != c[:, None], s, -np.inf).max(axis=1)
        names = np.array(self.units, dtype=object)
        out = {"class": names[self.class_units[c]], "fine_type": names[fine[best]], "similarity": similarity, "margin": margin}
        out["subgroup"] = self._within(z, c, "subgroup")
        return out

    def _within(self, z: np.ndarray, classes: np.ndarray, layer: str) -> np.ndarray:
        """Most similar centroid of a layer among the units of each cell's major class ("" where the class is not known)."""
        names, chosen = np.array(self.units, dtype=object), np.full(len(z), "", dtype=object)
        for k in np.unique(classes[classes >= 0]):
            members, rows = self._members[int(k), layer], np.flatnonzero(classes == k)
            if members.size:
                chosen[rows] = names[members[(z[rows] @ self.centroids[members].T).argmax(axis=1)]]
        return chosen

    def cells(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """The reference cells of the neighbour vote: representations, major class, fine-type unit and subgroup unit (-1: none)."""
        if self._cells is None:
            path = self.folder / "reference_cells.npz"
            if not path.exists():
                raise FileNotFoundError(f"{path} is not there; the neighbour vote reads it (lynkeus fetch --cells)")
            with np.load(path, allow_pickle=False) as z:
                self._cells = (unit(z["embeddings"]), z["classes"].astype(np.int64), z["fine_types"].astype(np.int64), z["subgroups"].astype(np.int64))
        return self._cells

    def vote(self, embedding: np.ndarray, k: int = 15, min_votes: int = 9) -> dict[str, np.ndarray]:
        """Neighbour vote of every cell against the reference cells, in two tiers.

        The major class is the one held by most of the `k` nearest reference cells (cosine similarity) if at least `min_votes`
        of them agree; fine type and subgroup are voted in the same way among the reference cells of that class.  Returns the
        unit id of every cell on the three layers ("" where the neighbours do not agree) and the share of the neighbours that
        hold the major class.
        """
        z = unit(embedding)
        bank, bank_class, bank_fine, bank_sub = self.cells()
        names = np.array(self.units + [""], dtype=object)
        found, share = vote(z, bank, bank_class, k, min_votes)
        c = np.array([int(x) if x != "" else -1 for x in found], dtype=np.int64)
        out = {"class": names[np.where(c >= 0, self.class_units[np.maximum(c, 0)], -1)], "votes": share}
        for layer, labels in (("fine_type", bank_fine), ("subgroup", bank_sub)):
            chosen = np.full(len(z), -1, dtype=np.int64)
            for cls in np.unique(c[c >= 0]):
                rows, members = np.flatnonzero(c == cls), np.flatnonzero(bank_class == cls)
                got, _ = vote(z[rows], bank[members], labels[members], k, min_votes)
                chosen[rows] = [int(x) if x != "" else -1 for x in got]
            out[layer] = names[chosen]
        return out

    # ------------------------------------------------------------------ states
    def states(self, embedding: np.ndarray, programs: np.ndarray, classes) -> np.ndarray:
        """State readout [cells, 17] of the programmes that have sentences; NaN where a programme is not read in the class.

        "sentence" programmes: similarity to the high sentence minus similarity to the low sentence of the cell's major class
        (the moderate sentence where a class has no low sentence).  "head" programmes: the score of the programme head.
        """
        z, c = unit(embedding).astype(np.float64), self.class_index(classes)
        out = np.full((len(z), len(self.state_programs)), np.nan)
        for k, name in enumerate(self.state_programs):
            rows = np.flatnonzero((c >= 0) & self.state_licensed[np.maximum(c, 0), k])
            if self.state_readouts[name] == "sentence":
                out[rows, k] = np.einsum("ij,ij->i", z[rows], self.state_directions[c[rows], k])
            else:
                out[rows, k] = np.asarray(programs, dtype=np.float64)[rows, k]
        return out

    # ------------------------------------------------------------------ displacements
    def shifts(self, delta: np.ndarray, units) -> dict[str, np.ndarray]:
        """A displacement of the representation read along the directions of each cell's unit and of its major class."""
        delta, u = np.asarray(delta, dtype=np.float64), self.unit_index(units)
        if (u < 0).any():
            raise KeyError("units holds a name that is not a unit of the atlas")
        c = self.unit_classes[u]

        def along(axes: np.ndarray, rows: np.ndarray) -> np.ndarray:
            return np.einsum("ij,ij->i", delta, axes[rows])

        return {"identity_shift": along(self.identity_axes, u), "class_shift": along(self.class_axes, c),
                "region_shift": along(self.region_axes, c), "state_shift": along(self.state_axes, c)}

    def toward_classes(self, delta: np.ndarray) -> np.ndarray:
        """Change of the cosine similarity to each of the 19 class centroids [cells, 19]."""
        return np.asarray(delta, dtype=np.float64) @ self.centroids[self.class_units].astype(np.float64).T


def vote(query: np.ndarray, reference: np.ndarray, labels, k: int = 15, min_votes: int = 9, block: int = 1024) -> tuple[np.ndarray, np.ndarray]:
    """Nearest-neighbour vote of query cells against reference cells, as used for the query data sets of the atlas.

    Every query cell takes the label held by most of its `k` nearest reference cells (cosine similarity) if at least
    `min_votes` of them agree, and "" otherwise.  Returns the labels (as text) and the share of the neighbours that hold them.
    For a second tier, call it again within a major class with the reference cells and labels of that class.
    """
    names, codes = np.unique(np.asarray(labels).astype(str), return_inverse=True)
    q, r = unit(query), unit(reference)
    k = min(k, len(r))
    out, share = np.full(len(q), "", dtype=object), np.zeros(len(q), dtype=np.float32)
    for start in range(0, len(q), block):
        s = q[start:start + block] @ r.T
        nearest = np.argpartition(-s, k - 1, axis=1)[:, :k]
        votes = np.zeros((len(s), len(names)), dtype=np.int32)
        np.add.at(votes, (np.repeat(np.arange(len(s)), k), codes[nearest].ravel()), 1)
        best = votes.argmax(axis=1)
        top = votes[np.arange(len(best)), best]
        share[start:start + block] = top / k
        out[start:start + block] = np.where(top >= min_votes, names[best], "")
    return out, share
