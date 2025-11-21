import torch
import torch.nn as nn
import torch.nn.functional as F
import sys
import json
import csv
import time
import pprint
import copy
import os
import random
import numpy as np
import toolbox as tb
import data_loader as dl
from cal_physics_loss import PhysicsLossFunction
from multiscale_operator.operators.gnn_perceiver import GraphPeceiverOperator
from torch_geometric.data import Data
from torch_geometric.loader import DataLoader
from sklearn.model_selection import train_test_split
from torch_geometric.nn import GCNConv, global_mean_pool
from omegaconf import DictConfig

# seed設定
SEED = 42
random.seed(SEED)
np.random.seed(SEED)
torch.manual_seed(SEED)

# 設定
PTH_ELEMENT_INDEX       = "../data/element_index.csv"
PTH_TEMPLATE_GRAPH      = "../data/template_graph.json"
PTH_GRAPH               = '../data/graph_test'
NUM_ELEMENT             = 2020
NUM_NODE                = 1070
SCALING_FACTOR_A        = 1e+6
NUM_EPOCHS              = 200
LEARNING_RATE           = 1e-4
NUM_DATALIMIT           = 60000
print(f"data dir @{PTH_GRAPH}")

# pyg-data読み込み
data_list,sample_data       = dl.json_to_data(NUM_DATALIMIT,PTH_ELEMENT_INDEX,PTH_GRAPH,PTH_TEMPLATE_GRAPH,NUM_ELEMENT,NUM_NODE)
train_indices, test_indices = train_test_split(range(len(data_list)), test_size=0.2, random_state=SEED)

# 訓練データとテストデータへの分割
train_data_list = [data_list[i] for i in train_indices]
test_data_list  = [data_list[i] for i in test_indices]
train_loader    = DataLoader(train_data_list,batch_size=32,shuffle = True)
test_loader     = DataLoader(test_data_list,batch_size =32,shuffle = False)

# 計算機を設定
device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
print("------------------------------------------------------")
print(f"device : {device}")
print("------------------------------------------------------")

# モデル初期化
dictcfg = {
    'mlp_hidden_layer':3,
    'num_message_passing':5,
}
cfg   = DictConfig(dictcfg)  
model = GraphPeceiverOperator(cfg)
model.init_shapes(sample_data)
model = model.to(device)

# 最適化手法の設定
optimizer = torch.optim.Adam(model.parameters(), lr=LEARNING_RATE)

# ロス保存リストの定義
train_loss_out  = []
train_nloss_out = []
train_wloss_out = []
test_loss_out   = []
test_nloss_out  = []
test_wloss_out  = []
test_mloss_out  = []

# 学習本文
start_learn = time.time()
for epoch in range(NUM_EPOCHS):
    model.train()
    total_loss  = 0.0
    total_nloss = 0.0
    total_wloss = 0.0
    
    for train_data in train_loader:
        optimizer.zero_grad()
        out                       = model(train_data.to(device))
        out_per_graph             = [out[train_data.ptr[i]:train_data.ptr[i+1]] for i in range(len(train_data.ptr)-1)]
        id_per_graph              = train_data.individual_id
        iron_node_index_per_graph = train_data.iron_node_index
        loss_list                 = []
        nloss_list                = []
        wloss_list                = []
        for i,out_i in enumerate(out_per_graph):
            paht_i       = id_per_graph[i]
            iron_index_i = iron_node_index_per_graph[i] 
            loss_i       = PhysicsLossFunction.apply(
                epoch,
                paht_i,
                iron_index_i, 
                out_i, 
                PTH_GRAPH, 
                NUM_ELEMENT
            )
            loss_list.append(loss_i)
            nloss_list.append(PhysicsLossFunction._nloss)
            wloss_list.append(PhysicsLossFunction._wloss)
        loss = torch.stack(loss_list).mean()
        loss.backward()
        nloss = sum(nloss_list) / len(nloss_list)
        wloss = sum(wloss_list) / len(wloss_list)
        optimizer.step()
        total_loss  += loss.item()
        total_nloss += nloss
        total_wloss += wloss
    train_loss_out.append(total_loss/len(train_loader))
    train_nloss_out.append(total_nloss/len(train_loader))
    train_wloss_out.append(total_wloss/len(train_loader))
    
    print(f'Epoch {epoch+1}, Loss: {total_loss/len(train_loader):.4f} NLoss: {total_nloss/len(train_loader)} WLoss: {total_wloss/len(train_loader)}')
    if (epoch + 1) % 10 == 0 or epoch == 0:
        torch.save(model.state_dict(), f"../result/weight/{epoch+1}_network_weights.pth")
        model.eval()  # モデルを評価モードに設定
        OutList    = []
        OutListMSE = []
        OutNList   = []
        OutWList   = []
        IdList     = []
        outlist    = []
        outlistmse = []
        outnlist   = []
        outwlist   = []
        idlist     = [] 
        test_loss  = 0.0
        test_nloss = 0.0
        test_wloss = 0.0
        test_mloss = 0.0
        with torch.no_grad():  
            for i,test_data in enumerate(test_loader):
                is_last       = (i == len(test_loader) - 1)
                out           = model(test_data.to(device))
                scaling_y     = SCALING_FACTOR_A * test_data.y
                _,eloss       = tb.mse_loss_pyg(out,scaling_y,test_data.batch)
                out_per_graph = [out[test_data.ptr[i]:test_data.ptr[i+1]] for i in range(len(test_data.ptr)-1)]
                id_per_graph  = test_data.individual_id
                iron_node_index_per_graph = test_data.iron_node_index
                loss_list  = []
                nloss_list = []
                wloss_list = []
                for i,out_i in enumerate(out_per_graph):
                    paht_i       = id_per_graph[i]
                    iron_index_i = iron_node_index_per_graph[i]
                    loss_i       = PhysicsLossFunction.apply(
                        epoch,
                        paht_i,
                        iron_index_i, 
                        out_i, 
                        PTH_GRAPH, 
                        NUM_ELEMENT
                    )

                    loss_list.append(loss_i)
                    nloss_list.append(PhysicsLossFunction._nloss)
                    wloss_list.append(PhysicsLossFunction._wloss)
                
                loss  = torch.stack(loss_list).mean()
                nloss = sum(nloss_list) / len(nloss_list)
                wloss = sum(wloss_list) / len(wloss_list) 
                mloss = torch.stack(eloss).mean()
                idlist.append(test_data.individual_id)
                outlist.append(loss_list)
                outnlist.append(nloss_list)
                outwlist.append(wloss_list)
                outlistmse.append(eloss)
                test_loss  += loss.item()
                test_nloss += nloss
                test_wloss += wloss
                test_mloss += mloss.item()
                if is_last:
                    OutList.append(outlist)
                    OutNList.append(outnlist)
                    OutWList.append(outwlist)
                    OutListMSE.append(outlistmse)
                    IdList.append(idlist)

        OutList_cpu    = [t.item() for t in tb.flatten_list(OutList)]
        OutNList_cpu   = [t for t in tb.flatten_list(OutNList)]
        OutWList_cpu   = [t for t in tb.flatten_list(OutWList)]
        OutListMSE_cpu = [t.item() for t in tb.flatten_list(OutListMSE)]
        IdList      = tb.flatten_list(IdList)
        tb.write_five_lists_to_csv(IdList,OutList_cpu,OutNList_cpu,OutWList_cpu,OutListMSE_cpu,f"../result/csv/{epoch+1}_table.csv",("id","FE-PINN-loss","N-Loss","W-Loss","MSE"))
        test_loss_out.append(test_loss/len(test_loader))
        test_nloss_out.append(test_nloss/len(test_loader))
        test_wloss_out.append(test_wloss/len(test_loader))
        test_mloss_out.append(test_mloss/len(test_loader))
        print(f'Test Loss @ {epoch+1}epoch: {test_loss/len(test_loader):.4f} NLoss: {test_nloss/len(test_loader)} WLoss: {test_wloss/len(test_loader)}')
    tb.write_three_lists_to_csv(tb.flatten_list(train_loss_out),tb.flatten_list(train_nloss_out),tb.flatten_list(train_wloss_out),f"../result/csv/train_learning.csv",("total_loss","normal_loss","waighted_loss"))
    tb.write_four_lists_to_csv(tb.flatten_list(test_loss_out),tb.flatten_list(test_nloss_out),tb.flatten_list(test_wloss_out),tb.flatten_list(test_mloss_out),f"../result/csv/test_learning.csv",("total_loss","normal_loss","waighted_loss","MSE"))

end_learn = time.time()
print(f"epoch num  :: {NUM_EPOCHS}")
print(f"learn time :: {end_learn - start_learn}[s]")
print("dane")


 



