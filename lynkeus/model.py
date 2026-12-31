"""Expression encoder of Lynkeus: gene tokens and expression bins in, cell representation and programme scores out."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import NamedTuple

import torch
import torch.nn.functional as F
from torch import nn


class Output(NamedTuple):
    embedding: torch.Tensor   # [cells, d_model], unit length
    programs: torch.Tensor    # [cells, n_programs]


class GeneEmbedding(nn.Module):
    def __init__(self, vocab_size: int, d_model: int, pad_id: int):
        super().__init__()
        self.embedding = nn.Embedding(vocab_size, d_model, padding_idx=pad_id)
        self.norm = nn.LayerNorm(d_model)

    def forward(self, gene_ids: torch.Tensor) -> torch.Tensor:
        return self.norm(self.embedding(gene_ids))


class BinEmbedding(nn.Module):
    """Expression bin, read as a number."""

    def __init__(self, d_model: int):
        super().__init__()
        self.linear1 = nn.Linear(1, d_model)
        self.linear2 = nn.Linear(d_model, d_model)
        self.norm = nn.LayerNorm(d_model)

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        return self.norm(self.linear2(F.relu(self.linear1(values.unsqueeze(-1)))))


class Block(nn.Module):
    """Post-norm Transformer block."""

    def __init__(self, d_model: int, n_heads: int, d_hidden: int, activation=F.relu, eps: float = 1e-5):
        super().__init__()
        self.attention = nn.MultiheadAttention(d_model, n_heads, batch_first=True)
        self.linear1 = nn.Linear(d_model, d_hidden)
        self.linear2 = nn.Linear(d_hidden, d_model)
        self.norm1 = nn.LayerNorm(d_model, eps)
        self.norm2 = nn.LayerNorm(d_model, eps)
        self.activation = activation

    def forward(self, x: torch.Tensor, padding: torch.Tensor) -> torch.Tensor:
        x = self.norm1(x + self.attention(x, x, x, key_padding_mask=padding, need_weights=False)[0])
        return self.norm2(x + self.linear2(self.activation(self.linear1(x))))


class Encoder(nn.Module):
    """Gene-identity and expression-bin embeddings are summed, so the bin of one gene can be rewritten while every other input stays fixed."""

    def __init__(self, vocab_size: int, d_model: int, n_heads: int, d_hidden: int, n_layers: int, n_programs: int, pad_id: int):
        super().__init__()
        self.d_model, self.n_programs, self.pad_id = d_model, n_programs, pad_id
        self.gene_embedding = GeneEmbedding(vocab_size, d_model, pad_id)
        self.bin_embedding = BinEmbedding(d_model)
        self.blocks = nn.ModuleList(Block(d_model, n_heads, d_hidden) for _ in range(n_layers))
        self.norm = nn.LayerNorm(d_model)
        self.program_head = nn.Linear(d_model, n_programs)

    def forward(self, gene_ids: torch.Tensor, values: torch.Tensor) -> Output:
        """gene_ids [cells, length] with <cls> first, <pad> where a position is empty; values [cells, length], the expression bins."""
        padding = gene_ids.eq(self.pad_id)
        x = self.gene_embedding(gene_ids) + self.bin_embedding(values)
        for block in self.blocks:
            x = block(x, padding)
        cls = x[:, 0].float()
        with torch.autocast(cls.device.type, enabled=False):
            embedding = F.normalize(self.norm(cls), dim=-1)
            programs = self.program_head(embedding * math.sqrt(self.d_model))
        return Output(embedding, programs)


def load_encoder(folder: str | Path, pad_id: int, device: str | torch.device = "cpu") -> Encoder:
    """Encoder with the released weights, in evaluation mode."""
    from safetensors.torch import load_file

    folder = Path(folder)
    config = json.loads((folder / "config.json").read_text(encoding="utf-8"))
    model = Encoder(config["vocab_size"], config["d_model"], config["n_heads"], config["d_hidden"], config["n_layers"], config["n_programs"], pad_id)
    model.load_state_dict(load_file(str(folder / "model.safetensors")), strict=True)
    return model.eval().requires_grad_(False).to(device)
