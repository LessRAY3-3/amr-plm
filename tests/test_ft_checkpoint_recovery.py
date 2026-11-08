"""Partial checkpoint recovery must never fabricate trained weights."""

from types import SimpleNamespace
from pathlib import Path
import sys

import pytest

pytest.importorskip("numpy")
pytest.importorskip("pandas")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts import ft_03_eval_ckpt as recovery


@pytest.fixture
def tiny_ft():
    torch = pytest.importorskip("torch")

    class Net(torch.nn.Module):
        def __init__(self, backbone, heads):
            super().__init__()
            self.backbone = backbone
            self.heads = heads

    def backbone(*args, **kwargs):
        base = torch.nn.Linear(2, 2)
        base.config = SimpleNamespace(hidden_size=2)
        return base

    ft = SimpleNamespace(load_backbone=backbone,
                         build_heads=lambda h, n: torch.nn.ModuleList(
                             [torch.nn.Linear(h, 1) for _ in range(n)]), build_net=Net)
    net = Net(backbone(), ft.build_heads(2, 2))
    return ft, net


def test_full_model_recovery_retains_every_tensor(tiny_ft):
    ft, net = tiny_ft
    restored, kind = recovery.load_net_state(
        ft, {"mode": "full", "net": net.state_dict()}, "stub", "cpu", 2, True)
    assert kind == "full-net"
    for key, value in net.state_dict().items():
        assert value.equal(restored.state_dict()[key])


def test_frozen_heads_recovery_is_complete(tiny_ft):
    ft, net = tiny_ft
    restored, kind = recovery.load_net_state(
        ft, {"mode": "frozen-head", "heads": net.heads.state_dict()}, "stub", "cpu", 2, True)
    assert kind == "frozen-heads-only"
    for key, value in net.heads.state_dict().items():
        assert value.equal(restored.heads.state_dict()[key])


def test_full_training_cannot_restore_only_heads():
    # Rejection must occur before even loading an expensive pretrained backbone.
    with pytest.raises(SystemExit, match="trained backbone is missing"):
        recovery.load_net_state(None, {"mode": "full", "heads": {}}, "stub", "cpu", 2, True)


@pytest.mark.parametrize("key", ["backbone.weight", "heads.1.bias"])
def test_full_model_missing_tensor_rejected(tiny_ft, key):
    ft, net = tiny_ft
    state = dict(net.state_dict())
    del state[key]
    with pytest.raises(SystemExit, match="incomplete or incompatible"):
        recovery.load_net_state(ft, {"mode": "full", "net": state}, "stub", "cpu", 2, True)


def test_partial_frozen_head_rejected(tiny_ft):
    ft, net = tiny_ft
    with pytest.raises(SystemExit, match="incomplete or incompatible"):
        recovery.load_net_state(ft, {"mode": "frozen-head", "heads": {
            "0.weight": net.heads[0].weight}}, "stub", "cpu", 2, True)


@pytest.mark.parametrize("payload", [
    {"heads": {}}, {"mode": "full", "net": {}, "heads": {}},
    {"mode": "full", "net": {}, "meta": {"mode": "frozen-head"}},
])
def test_invalid_checkpoint_mode_or_payload_rejected_before_loading(payload):
    with pytest.raises(SystemExit):
        recovery.load_net_state(None, payload, "stub", "cpu", 2, True)


def test_outer_fold_mismatch_rejected():
    args = SimpleNamespace(model="stub", ckpt="seed42/checkpoint.pt", outer_fold="time",
                           exclude_eval=False)
    meta = dict(model="stub", seed=42, outer_fold="random", exclusion={},
                exclude_eval=False, eval_allele_scope="intact")
    with pytest.raises(SystemExit, match="outer_fold"):
        recovery.check_meta_consistency(meta, args, {}, "intact", set())
