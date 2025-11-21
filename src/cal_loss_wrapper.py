import numpy as np
import os
import toolbox as tb
import cal_loss
from concurrent.futures import ProcessPoolExecutor, as_completed

def cal_loss_cpp(epoch,path, iron_index,out, dir, total_element_num):
    
    json_mesh = tb.read_Json(os.path.join(dir, path))
    material_list = [json_mesh['Element'][i][0] for i in range(total_element_num)]

    loss, nloss, wloss, DLDA = cal_loss.cal_loss(
        epoch,
        len(out),
        iron_index,
        total_element_num,
        out,
        np.array(material_list)
    )
    return path, loss, nloss, wloss, DLDA
