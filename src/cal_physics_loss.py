import numpy as np
import torch
import cal_loss_wrapper as cl

class PhysicsLossFunction(torch.autograd.Function):
    @staticmethod
    def forward(ctx, epoch,id_per_graph,iron_index_per_graph,out_per_graph,directory,total_element_num):
        # NumPyへ変換してC++に渡す
        dtype  = out_per_graph.dtype
        device = out_per_graph.device 

        out_per_graph_np = out_per_graph.detach().cpu().numpy().flatten()
        id,loss_val,nloss,wloss,grad_np = cl.cal_loss_cpp(epoch,id_per_graph,iron_index_per_graph,out_per_graph_np,directory,total_element_num,)
        
        grad_tensor = torch.tensor(grad_np, dtype=dtype, device=device)
        ctx.save_for_backward(grad_tensor)

        PhysicsLossFunction._nloss = nloss
        PhysicsLossFunction._wloss = wloss

        return torch.tensor(loss_val,dtype=dtype, device=device)

    @staticmethod
    def backward(ctx, grad_output):
        grad_tensor, = ctx.saved_tensors
        grad_tensor  = grad_tensor.view(-1, 1)
        return None, None, None, grad_output * grad_tensor, None, None
