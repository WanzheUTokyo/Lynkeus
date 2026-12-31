"""The text encoder (skipped when its files are not there)."""
import unittest

import numpy as np

from lynkeus import Lynkeus, fetch_weights, weights_dir
from lynkeus.reference import LEVELS
from lynkeus.text import split_words
from lynkeus.weights import FILES, TEXT_FILES

READY = all((weights_dir() / name).exists() for name in FILES | TEXT_FILES)


class WordTest(unittest.TestCase):
    def test_words(self):
        self.assertEqual(split_words("  THIS cell\tis a Müller glial-cell (retina). "), ["this", "cell", "is", "a", "muller", "glial", "-", "cell", "(", "retina", ")", "."])
        self.assertEqual(split_words("IFN-\u03b2\u00a0high,low"), ["ifn", "-", "\u03b2", "high", ",", "low"])
        self.assertEqual(split_words("a\x00b\u200bc \u7ec6\u80de"), ["abc", "\u7ec6", "\u80de"])
        self.assertEqual(split_words(" \n "), [])


@unittest.skipUnless(READY, "files of the text encoder not found")
class TextTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = Lynkeus.from_pretrained()
        cls.text = cls.model.text

    def test_files_match_the_release(self):
        fetch_weights(text=True)

    def test_sentences(self):
        text, tokenizer = self.text, self.text.tokenizer
        self.assertEqual(text.identity_sentence("BC"), "This cell is a retinal bipolar neuron.")
        self.assertEqual(text.identity_sentence("BC", "DB4a"), "This cell is a retinal bipolar neuron, subtype DB4a.")
        self.assertEqual(text.state_sentence("Rod", "PHOTOTRANSDUCTION_OUTER_SEGMENT", "high"),
                         "This cell is a retinal rod photoreceptor cell. High photoreceptor outer-segment light-transduction machinery.")
        self.assertEqual(sorted(text.identity_phrases), sorted(self.model.reference.classes))
        self.assertEqual(list(text.state_phrases), self.model.reference.state_programs)
        ids = tokenizer(text.identity_sentence("BC"))
        self.assertEqual((ids[0], ids[-1]), (tokenizer.cls_id, tokenizer.sep_id))
        self.assertEqual(tokenizer("  THIS  cell\tis a retinal BIPOLAR neuron . "), ids)
        self.assertEqual(tokenizer.tokens("[MASK]"), [tokenizer.ids["[MASK]"]])
        self.assertEqual(tokenizer("")[1:-1], [])
        with self.assertRaises(ValueError):
            tokenizer("cell " * 600)

    def test_state_sentences_give_the_reference_representations(self):
        ref = self.model.reference
        for name in ("Rod", "MG", "Fibroblast"):
            c = ref.classes.index(name)
            sentences = [self.text.state_sentence(name, p, level) for p in ref.state_programs for level in LEVELS]
            z = self.model.encode_text(sentences).reshape(len(ref.state_programs), len(LEVELS), -1)
            self.assertTrue(np.isfinite(z).all() and np.allclose(np.linalg.norm(z, axis=-1), 1, atol=1e-5))
            self.assertGreater(np.sum(z * ref.state_text[c], axis=-1).min(), 0.999)          # the reference was encoded in 16-bit precision

    def test_result_does_not_depend_on_batches(self):
        sentences = [self.text.identity_sentence(c) for c in self.model.reference.classes] + ["A cell."]
        a, b = self.model.encode_text(sentences), self.model.encode_text(sentences, batch_size=5)
        self.assertLess(np.abs(a - b).max(), 1e-5)
        self.assertLess(np.abs(self.model.encode_text(sentences[-1]) - a[-1]).max(), 1e-5)
        self.assertEqual(self.model.encode_text([]).shape, (0, 512))


if __name__ == "__main__":
    unittest.main()
