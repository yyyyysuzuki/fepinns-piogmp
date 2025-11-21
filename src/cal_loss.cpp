#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

//#include <iostream>
#include "cal_matrix.h"

using namespace std;
namespace py = pybind11;

std::tuple<double, double, double, py::array_t<double>> cal_loss(int epoch,int node_num,std::vector<int>& iron_index_py,int element_num,py::array_t<double> np_predict_a,py::array_t<int> np_material){
    double* predict_a = new double[node_num]();
    int* material     = new int[element_num]();

    for(int i = 0; i < node_num; i++) {
        predict_a[i] = np_predict_a.mutable_at(i);
    }
    for(int i = 0; i < element_num; i++) {
        material[i] = np_material.mutable_at(i);
    }

    cal_matrix Cal_Matrix(node_num,element_num);
    Cal_Matrix.cal(epoch, predict_a,material,iron_index_py);

    double* DLDA  = Cal_Matrix.RetDLDA();
    double  Loss  = Cal_Matrix.RetLoss();
    double  NLoss = Cal_Matrix.RetNLoss();
    double  WLoss = Cal_Matrix.RetWLoss(); 

    auto np_dlda = py::array_t<double>(node_num);
    auto buf = np_dlda.mutable_unchecked<1>();
    for (int i = 0; i < node_num; ++i) {
        buf(i) = DLDA[i];
    }

    delete[] predict_a;
    delete[] material;

    return std::make_tuple(Loss, NLoss, WLoss, np_dlda);
}

PYBIND11_MODULE(cal_loss, m) {
    // 関数をPythonにバインディング
    m.def("cal_loss", &cal_loss);
}