"""Text encoder of Lynkeus: sentences in, representations in the space of the cells out."""
from __future__ import annotations

import json
import re
import unicodedata
from pathlib import Path
from typing import Iterable

import numpy as np
import torch
import torch.nn.functional as F
from torch import nn

from .model import Block

# Ideographs are tokens of their own.
IDEOGRAPHS = ((0x4E00, 0x9FFF), (0x3400, 0x4DBF), (0xF900, 0xFAFF), (0x20000, 0x2A6DF), (0x2A700, 0x2B73F), (0x2B740, 0x2B81F),
              (0x2B820, 0x2CEAF), (0x2F800, 0x2FA1F))
LEVEL_WORDS = {"low": "Low", "moderate": "Moderate", "high": "High"}


def is_punctuation(c: str) -> bool:
    code = ord(c)
    return 33 <= code <= 47 or 58 <= code <= 64 or 91 <= code <= 96 or 123 <= code <= 126 or unicodedata.category(c).startswith("P")


def split_words(text: str) -> list[str]:
    """Lower-cased words of a text without accents; every punctuation mark and every ideograph is a word."""
    kept = []
    for c in text:
        code = ord(c)
        if c in "\t\n\r":
            kept.append(" ")
        elif code == 0xFFFD or unicodedata.category(c) in ("Cc", "Cf", "Co"):
            continue
        elif c.isspace():
            kept.append(" ")
        elif any(low <= code <= high for low, high in IDEOGRAPHS):
            kept.append(f" {c} ")
        else:
            kept.append(c)
    plain = "".join(c.lower() for c in unicodedata.normalize("NFD", "".join(kept)) if unicodedata.category(c) != "Mn")
    words, word = [], []
    for c in plain:
        if c.isspace() or is_punctuation(c):
            if word:
                words.append("".join(word))
                word = []
            if not c.isspace():
                words.append(c)
        else:
            word.append(c)
    if word:
        words.append("".join(word))
    return words


class WordPiece:
    """Token ids of a sentence: [CLS], the word pieces of its words, [SEP]."""

    def __init__(self, vocabulary: str | Path, config: dict):
        with open(vocabulary, encoding="utf-8", newline="\n") as fh:
            self.ids = {line.rstrip("\n"): i for i, line in enumerate(fh)}
        special = [config[name] for name in ("pad_token", "unknown_token", "cls_token", "sep_token", "mask_token")]
        self.pad_id, self.unknown_id, self.cls_id, self.sep_id = (self.ids[token] for token in special[:4])
        self.special = re.compile("(" + "|".join(re.escape(token) for token in special) + ")")
        self.max_tokens, self.max_word = config["max_tokens"], config["max_word_length"]

    def pieces(self, word: str) -> list[int]:
        """Longest pieces first; a word with a part outside the vocabulary is unknown as a whole."""
        if len(word) > self.max_word:
            return [self.unknown_id]
        found, start = [], 0
        while start < len(word):
            for end in range(len(word), start, -1):
                piece = self.ids.get(word[start:end] if start == 0 else "##" + word[start:end])
                if piece is not None:
                    break
            else:
                return [self.unknown_id]
            found.append(piece)
            start = end
        return found

    def tokens(self, text: str) -> list[int]:
        """Word pieces of a text; the name of a special token stands for that token."""
        ids = []
        for part in self.special.split(text):
            ids += [self.ids[part]] if self.special.fullmatch(part) else [piece for word in split_words(part) for piece in self.pieces(word)]
        return ids

    def __call__(self, sentence: str) -> list[int]:
        ids = [self.cls_id] + self.tokens(sentence) + [self.sep_id]
        if len(ids) > self.max_tokens:
            raise ValueError(f"a sentence takes at most {self.max_tokens} tokens, this one has {len(ids)}")
        return ids


class TextEncoder(nn.Module):
    """Transformer over the word pieces of a sentence; the state of [CLS] is projected to the dimension of the cell representation."""

    def __init__(self, vocab_size: int, d_model: int, n_heads: int, d_hidden: int, n_layers: int, max_tokens: int, norm_eps: float,
                 d_adapter: int, d_output: int, pad_id: int):
        super().__init__()
        self.d_output, self.pad_id = d_output, pad_id
        self.token_embedding = nn.Embedding(vocab_size, d_model, padding_idx=pad_id)
        self.segment_embedding = nn.Parameter(torch.zeros(d_model))
        self.position_embedding = nn.Embedding(max_tokens, d_model)
        self.embedding_norm = nn.LayerNorm(d_model, norm_eps)
        self.blocks = nn.ModuleList(Block(d_model, n_heads, d_hidden, F.gelu, norm_eps) for _ in range(n_layers))
        self.linear1 = nn.Linear(d_model, d_adapter)
        self.linear2 = nn.Linear(d_adapter, d_output)
        self.adapter_norm = nn.LayerNorm(d_output)
        self.norm = nn.LayerNorm(d_output)

    def forward(self, token_ids: torch.Tensor) -> torch.Tensor:
        """token_ids [sentences, length] with [CLS] first and [PAD] last; unit vectors [sentences, d_output]."""
        padding = token_ids.eq(self.pad_id)
        x = self.token_embedding(token_ids) + self.segment_embedding + self.position_embedding.weight[:token_ids.shape[1]]
        x = self.embedding_norm(x)
        for block in self.blocks:
            x = block(x, padding)
        x = self.adapter_norm(F.gelu(self.linear2(F.gelu(self.linear1(x[:, 0])))))
        return F.normalize(self.norm(x), dim=-1)


class Text:
    """The text encoder with its tokenizer and the wording of the identity and state sentences.

    identity_phrases   how each of the 19 major classes is named in a sentence
    state_phrases      how each of the 17 programmes with sentences is named, in the phrasing that took no part in pretraining
    """

    def __init__(self, folder: str | Path, device: str | torch.device = "cpu"):
        from safetensors.torch import load_file

        folder = Path(folder)
        config = json.loads((folder / "text_config.json").read_text(encoding="utf-8"))
        self.identity_phrases: dict[str, str] = dict(config["identity_phrases"])
        self.state_phrases: dict[str, str] = dict(config["state_phrases"])
        self.tokenizer = WordPiece(folder / "text_vocab.txt", config)
        self.device = torch.device(device)
        self.model = TextEncoder(config["vocab_size"], config["d_model"], config["n_heads"], config["d_hidden"], config["n_layers"], config["max_tokens"],
                                 config["norm_eps"], config["d_adapter"], config["d_output"], self.tokenizer.pad_id)
        self.model.load_state_dict(load_file(str(folder / "text_encoder.safetensors")), strict=True)
        self.model.eval().requires_grad_(False).to(self.device)

    def identity_sentence(self, major_class: str, fine_type: str | None = None) -> str:
        """The sentence of a major class, or of a published fine type of it."""
        phrase = self.identity_phrases[major_class]
        return f"This cell is {phrase}." if fine_type is None else f"This cell is {phrase}, subtype {fine_type}."

    def state_sentence(self, major_class: str, program: str, level: str) -> str:
        """The sentence of a programme at a level ("low", "moderate" or "high") in a major class."""
        return f"{self.identity_sentence(major_class)} {LEVEL_WORDS[level]} {self.state_phrases[program]}."

    @torch.no_grad()
    def encode(self, sentences: str | Iterable[str], batch_size: int = 64) -> np.ndarray:
        """Representation [sentences, 512] (unit length)."""
        ids = [self.tokenizer(s) for s in ([sentences] if isinstance(sentences, str) else sentences)]
        out = np.empty((len(ids), self.model.d_output), dtype=np.float32)
        order = sorted(range(len(ids)), key=lambda i: len(ids[i]))
        for start in range(0, len(ids), batch_size):
            rows = order[start:start + batch_size]
            batch = np.full((len(rows), len(ids[rows[-1]])), self.tokenizer.pad_id, dtype=np.int64)
            for k, row in enumerate(rows):
                batch[k, :len(ids[row])] = ids[row]
            out[rows] = self.model(torch.from_numpy(batch).to(self.device)).float().cpu().numpy()
        return out
