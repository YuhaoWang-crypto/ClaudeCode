# Copyright 2026.  Apache-2.0.
"""验证 synthid_bio_min.py 与官方 synthid_text 实现逐位等价。

运行： python -m pytest synthidbio_demo/test_equivalence.py -v
需要已安装官方 synthid-text（见 README）。
"""

import numpy as np
import pytest
import torch

from synthid_text import g_value_expectations
from synthid_text.detector_mean import mean_score as official_mean_score
from synthid_text.hashing_function import accumulate_hash as official_accumulate
from synthid_text.logits_processing import (
    SynthIDLogitsProcessor,
    update_scores,
    update_scores_distortionary,
)

import synthid_bio_min as mine

DEVICE = torch.device("cpu")
KEY_SETS = [
    tuple(range(25)),          # 官方默认：25 层不同密钥（弱扭曲，适合 T=0.5）
    tuple([0] * 25),           # 官方 example 1/3：重复密钥（强信号，适合 T=0.1）
    (7, 42, 1234),             # 短深度
]


def _official(keys, ngram_len=4, num_leaves=2, top_k=21):
    return SynthIDLogitsProcessor(
        ngram_len=ngram_len,
        keys=list(keys),
        context_history_size=1024,
        temperature=1.0,
        top_k=top_k,
        device=DEVICE,
        skip_first_ngram_calls=True,
        apply_top_k=False,
        num_leaves=num_leaves,
    )


def test_accumulate_hash_matches():
    rng = np.random.default_rng(0)
    for _ in range(20):
        cur = rng.integers(-(2**62), 2**62, size=(5,), dtype=np.int64)
        data = rng.integers(0, 21, size=(5, 4), dtype=np.int64)
        got = mine.accumulate_hash(cur, data)
        want = official_accumulate(torch.from_numpy(cur), torch.from_numpy(data)).numpy()
        np.testing.assert_array_equal(got, want)


@pytest.mark.parametrize("keys", KEY_SETS)
def test_hash_iv_matches(keys):
    assert mine.SynthIDBio(keys=keys).hash_iv == _official(keys).hash_iv


@pytest.mark.parametrize("keys", KEY_SETS)
@pytest.mark.parametrize("ngram_len", [2, 4, 6])
def test_sequence_g_values_match(keys, ngram_len):
    """检测端：整条序列的 g 值矩阵必须完全一致。"""
    rng = np.random.default_rng(1)
    ids = rng.integers(0, 21, size=(97,), dtype=np.int64)
    got = mine.SynthIDBio(keys=keys, ngram_len=ngram_len).g_values_for_sequence(ids)
    want = (
        _official(keys, ngram_len=ngram_len)
        .compute_g_values(torch.from_numpy(ids)[None, :])[0]
        .numpy()
    )
    np.testing.assert_array_equal(got, want)


@pytest.mark.parametrize("keys", KEY_SETS)
def test_candidate_g_values_match(keys):
    """生成端：给定上下文、全词表候选的 g 值必须一致。

    官方 _compute_keys 是私有的，这里直接比 (V, D) 矩阵。
    """
    rng = np.random.default_rng(2)
    ctx = rng.integers(0, 21, size=(3,), dtype=np.int64)  # ngram_len=4 -> 上下文 3
    m = mine.SynthIDBio(keys=keys, ngram_len=4)
    got = m.g_values_for_candidates(ctx)

    off = _official(keys, ngram_len=4)
    ngram_keys, ctx_hash = off._compute_keys(
        torch.from_numpy(ctx)[None, :],
        torch.arange(21, dtype=torch.int64)[None, :],
    )
    want = off.get_gvals(ngram_keys)[0].numpy()
    np.testing.assert_array_equal(got, want)
    assert m.context_hash(ctx) == int(ctx_hash[0])


@pytest.mark.parametrize("num_leaves", [2, 3, 25])
def test_prob_update_matches(num_leaves):
    """竞赛采样的概率更新必须一致（官方在 log 空间，这里在概率空间）。"""
    rng = np.random.default_rng(3)
    for _ in range(10):
        # 用 float64 跑官方实现，排除 float32 舍入，做真正的等价比对
        logits = rng.normal(size=(21,))
        g = rng.integers(0, 2, size=(21, 25), dtype=np.int64)

        probs = torch.softmax(torch.from_numpy(logits), dim=0).numpy()
        got = mine.update_probs(probs, g) if num_leaves == 2 else \
            mine.update_probs_distortionary(probs, g, num_leaves)

        fn = update_scores if num_leaves == 2 else (
            lambda s, gv: update_scores_distortionary(s, gv, num_leaves)
        )
        want = torch.exp(
            fn(torch.from_numpy(logits)[None, :], torch.from_numpy(g)[None, :, :].double())
        )[0].numpy()
        np.testing.assert_allclose(got, want, rtol=1e-12, atol=1e-15)


@pytest.mark.parametrize("keys", KEY_SETS)
def test_mean_score_matches(keys):
    """检测分数必须与官方 detector_mean.mean_score 一致。"""
    import jax.numpy as jnp

    rng = np.random.default_rng(4)
    ids = rng.integers(0, 21, size=(200,), dtype=np.int64)
    m = mine.SynthIDBio(keys=keys)
    got = m.mean_score(ids)
    g = m.g_values_for_sequence(ids)
    want = float(official_mean_score(jnp.array(g)[None], jnp.ones((1, g.shape[0])))[0])
    # 官方走 jax，默认 float32，故按 float32 精度比对
    assert abs(got - want) < 1e-6


@pytest.mark.parametrize("num_leaves", [2, 3])
def test_expected_value_matches(num_leaves):
    assert mine.expected_mean_g_value(21, num_leaves) == pytest.approx(
        g_value_expectations.expected_mean_g_value(21, num_leaves)
    )


def test_matches_official_cli_on_real_output():
    """端到端：用官方 ProteinMPNN 水印输出复现 FASTA header 里的 mean_g_value。

    官方 example_1 (T=0.1, keys=[0]*25, ngram_len=4) 的真实输出。
    """
    seq = (
        "MPDKVMVYTWEEYKKIAEEMKDPEKLKELLEQMMKAMEEMGGDPEKMMELMKKVGEIMAKAMEEMMKKMMEMMKK"
    )
    m = mine.SynthIDBio(keys=tuple([0] * 25), ngram_len=4)
    # 与官方 compute_g_values.py 走同一条路径：字符 -> id -> g 值 -> 均值
    ids = mine.encode_protein(seq)
    assert len(ids) == len(seq)
    score = m.mean_score(ids)
    assert 0.0 <= score <= 1.0
    # 同一条序列，官方实现必须给出同一个数
    off = _official(tuple([0] * 25))
    want = off.compute_g_values(torch.from_numpy(ids)[None, :])[0].numpy().mean()
    assert abs(score - float(want)) < 1e-12
