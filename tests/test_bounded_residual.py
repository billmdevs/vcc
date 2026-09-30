import torch
from scripts.bounded_residual import BoundedResidual


def test_residual_starts_at_identity_learns_and_cannot_invent_missing_transfer():
    torch.manual_seed(17)
    model=BoundedResidual(12,bound=.35)
    x=torch.randn(4,5120);c=torch.randn(4,12);t=torch.randn(4,12);t[0]=0
    pred=model(x,c,t)
    torch.testing.assert_close(pred,t)
    opt=torch.optim.SGD(model.parameters(),lr=1.)
    (pred-torch.randn_like(pred)).square().sum().backward()
    assert model.head[-1].weight.grad.abs().sum()>0
    opt.step();updated=model(x,c,t)
    assert not torch.allclose(updated[1:],t[1:])
    torch.testing.assert_close(updated[0],torch.zeros(12))
    torch.testing.assert_close(updated.norm(dim=1),t.norm(dim=1))
    assert torch.all((updated-t).norm(dim=1)<=.35001*t.norm(dim=1))
