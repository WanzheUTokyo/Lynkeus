"""The released model on the demo cells (skipped when the model files or the demo data are not there)."""
import unittest
from pathlib import Path

import numpy as np

from lynkeus import Lynkeus, fetch_weights, weights_dir
from lynkeus.weights import FILES

DEMO = Path(__file__).resolve().parent.parent / "examples" / "demo_eye_counts.h5ad"
READY = DEMO.exists() and all((weights_dir() / name).exists() for name in FILES)


@unittest.skipUnless(READY, "model files or demo data not found")
class ModelTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import anndata as ad

        cls.model = Lynkeus.from_pretrained()
        cls.adata = cls.model.embed(ad.read_h5ad(DEMO))
        cls.cells = cls.model.tokenize(cls.adata)

    def test_files_match_the_release(self):
        fetch_weights()

    def test_embedding(self):
        z = self.adata.obsm["X_lynkeus"]
        self.assertEqual(z.shape, (self.adata.n_obs, 512))
        self.assertTrue(np.isfinite(z).all() and np.allclose(np.linalg.norm(z, axis=1), 1, atol=1e-5))
        self.assertEqual(list(self.adata.obsm["lynkeus_programs"].columns), self.model.reference.programs)
        self.assertEqual(self.adata.obsm["lynkeus_programs"].shape[1], 19)

    def test_reference(self):
        ref = self.model.reference
        self.assertEqual((len(ref.classes), len(ref.units), len(ref.state_programs)), (19, 367, 17))
        self.assertEqual({layer: int((ref.unit_layers == layer).sum()) for layer in ("class", "fine_type", "subgroup")},
                         {"class": 19, "fine_type": 126, "subgroup": 222})
        self.assertEqual(int(ref.state_licensed[:, :17].sum()), 57)
        self.assertEqual(sorted(ref.state_readouts[p] for p in ref.state_programs).count("sentence"), 13)

    def test_identity(self):
        obs, ref = self.adata.obs, self.model.reference
        self.assertGreater((obs["lynkeus_major_class"].astype(str) == obs["major_class"].astype(str)).mean(), 0.95)
        self.assertGreater((obs["lynkeus_fine_type"].astype(str) == obs["fine_type"].astype(str)).mean(), 0.80)
        self.assertGreater((obs["lynkeus_segment"].astype(str) == obs["segment"].astype(str)).mean(), 0.97)
        self.assertTrue(obs["lynkeus_subgroup"].notna().all() and obs["lynkeus_fine_type"].notna().all())
        found = ref.annotate(self.adata.obsm["X_lynkeus"])
        for layer in ("fine_type", "subgroup"):                                  # the units of a cell lie in its major class
            self.assertTrue(np.array_equal(ref.unit_classes[ref.unit_index(found[layer])], ref.unit_classes[ref.unit_index(found["class"])]))
        self.assertTrue((found["margin"] > 0).all())

    @unittest.skipUnless((weights_dir() / "reference_cells.npz").exists(), "reference cells of the neighbour vote not found")
    def test_vote(self):
        voted = self.model.embed(self.adata.copy(), vote=True)
        obs = voted.obs
        given = obs["lynkeus_major_class"].notna()
        self.assertGreater(given.mean(), 0.90)
        self.assertGreater((obs["lynkeus_major_class"].astype(str) == obs["major_class"].astype(str))[given].mean(), 0.95)
        self.assertTrue(((obs["lynkeus_votes"] >= 9 / 15 - 1e-6) == given).all(), "a major class is given with at least 9 of 15 votes")
        self.assertTrue(np.isnan(voted.obsm["lynkeus_states"].to_numpy()[~given.to_numpy()]).all())
        with self.assertRaises(ValueError):
            self.model.embed(self.adata.copy(), major_class="major_class", vote=True)

    def test_states_are_read_in_licensed_classes_only(self):
        ref, states = self.model.reference, self.adata.obsm["lynkeus_states"]
        self.assertEqual(list(states.columns), ref.state_programs)
        classes = ref.class_index(self.adata.obs["lynkeus_major_class"].astype(str))
        self.assertTrue(np.array_equal(np.isfinite(states.to_numpy()), ref.state_licensed[classes][:, :17]))
        given = self.model.embed(self.adata.copy(), major_class="major_class")
        own = ref.class_index(given.obs["major_class"].astype(str))
        self.assertTrue(np.array_equal(np.isfinite(given.obsm["lynkeus_states"].to_numpy()), ref.state_licensed[own][:, :17]))

    def test_result_does_not_depend_on_batches(self):
        a, _ = self.model.encode(self.cells, batch_size=32)
        b, _ = self.model.encode(self.cells, batch_size=7)
        self.assertLess(np.abs(a - b).max(), 1e-4)
        self.assertLess(np.abs(a - self.adata.obsm["X_lynkeus"]).max(), 1e-4)

    def test_perturb(self):
        result = self.model.perturb(self.cells, "GRM6")
        self.assertTrue(0 < len(result) < len(self.cells))
        self.assertTrue((result.displacement > 0).all())
        frame = result.frame()
        self.assertEqual(len(frame), len(result))
        self.assertEqual(int(result.summary()["cells"].iloc[0]), len(result))
        self.assertEqual(result.toward_classes.shape, (len(result), 19))
        up, down = self.model.perturb(self.cells, "GRM6", bins=2), self.model.perturb(self.cells, "GRM6", bins=-2)
        self.assertTrue(0 < len(up) <= len(result) and 0 < len(down) <= len(result))
        fine = self.model.perturb(self.cells, "GRM6", layer="fine_type")
        self.assertTrue(np.array_equal(fine.cells, result.cells) and np.allclose(fine.displacement, result.displacement))
        self.assertTrue(all(":fine:" in u for u in fine.units))
        with self.assertRaises(KeyError):
            self.model.perturb(self.cells, "not a gene")
        with self.assertRaises(ValueError):
            self.model.perturb(self.cells, "GRM6", bins=2, write=35)

    def test_write(self):
        written = self.model.perturb(self.cells, "NR2E3", write=35)
        expressed = self.model.perturb(self.cells, "NR2E3")
        self.assertEqual(len(written) + len(expressed), len(self.cells), "a gene is written into the cells that do not hold it")
        self.assertTrue((written.displacement > 0).all())

    def test_programme_occlusion(self):
        genes = ["GRM6", "TRPM1", "GPR179", "NYX", "LRIT3"]
        together = self.model.perturb(self.cells, genes)
        single = self.model.perturb(self.cells, "GRM6")
        self.assertTrue(np.isin(single.cells, together.cells).all())
        self.assertEqual(together.edit, "5 genes zero")


if __name__ == "__main__":
    unittest.main()
