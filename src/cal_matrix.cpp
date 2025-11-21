#include "cal_matrix.h"
#include "setting.h"
#include "GenMatrix.h"
#include <valarray>

cal_matrix::cal_matrix(int totalnodenumber,int totalelementnumber) {
    TotalNodeNumber    = totalnodenumber;
    TotalElementNumber = totalelementnumber;

    Loss  = 0.0;
    NLoss = 0.0;
    WLoss = 0.0; 

    DLDA         = new double[TotalNodeNumber]();
    NodeData     = new double*[TotalNodeNumber]();
    ElementData  = new int*[TotalElementNumber]();

    for(int i = 0; i< TotalNodeNumber; i++){
        NodeData[i] = new double[3]();
    }
    for(int i = 0; i < TotalElementNumber; i++){
        ElementData[i] = new int[3]();
    }
}

cal_matrix::~cal_matrix() {
    for(int i = 0; i < TotalNodeNumber; i++){
        delete[] NodeData[i];
    }
    delete[] NodeData;
    for(int i = 0; i < TotalElementNumber; i++){
        delete[] ElementData[i];
    }
    delete[] ElementData;
    delete[] DLDA;
}

void cal_matrix::cal(int epoch, double* predict_a,int* material,vector<int>& iron_index){
    read_mesh1(Msh1File,NodeData,ElementData,TotalNodeNumber,TotalElementNumber);
    //cout << " iron :: " << iron_weight << endl;
    std::vector<int> BoundNode;
    GetBoundNode(NodeData, BoundNode);
    //cout <<  "固定境界接点数 : " << BoundNode.size() << endl;

    double* delta = new double[TotalElementNumber]();
    double (*S)[3][3] = new double[TotalElementNumber][3][3];

    CalDelta(delta,material);
    CalS(S,delta,material);

    double* b    = new double[TotalNodeNumber]();
    for (int i = 0; i < TotalNodeNumber; i++){
        b[i] = 0.0;
    }

    GenMatrix K(TotalNodeNumber);

    for(int ele = 0; ele < TotalElementNumber; ele++){
        int Material = material[ele];
        int e[3] = {ElementData[ele][0], ElementData[ele][1], ElementData[ele][2]};
        
        double Nyu = GetNyu(Material);

        if(Material == coilNumber){
            for (int i = 0; i < 3; i++) {
                b[e[i]] += delta[ele] * Jo / 3.0;
            }
        }

        for(int i = 0; i < 3; i++) {
            for(int j = 0; j < 3; j++){
                K.add(e[i], e[j], ((Nyu * S[ele][i][j])));
            }
        }
    } 

    K.setBoundaryCondition(b, BoundNode, 0.0);
    double* KA    = new double[TotalNodeNumber]();
    for (int i = 0; i < TotalNodeNumber; i++){
        KA[i] = 0.0;
    }

    GenMatrix::productAX(K, predict_a, KA);

    double* KA_B  =  new double[TotalNodeNumber]();
    //double TmpL  = 0.0;
    double TmpNL = 0.0;
    double TmpWL = 0.0;
    int    WNum  = 0;
    double local_iron_weight = 0.0;
    if (epoch > start_weight_time-1){
        local_iron_weight = iron_weight;
    }
    else{
        local_iron_weight = 1.0;
    }

    int*    flag   = new int[TotalNodeNumber]();

    for (int i = 0;i < TotalNodeNumber; i++){
        flag[i]   = 0;
    }

    for (int idx : iron_index){
        if (idx >= 0 && idx < TotalNodeNumber){
            if (std::find(BoundNode.begin(), BoundNode.end(), idx) == BoundNode.end()) {
                flag[idx]     = 1;
                WNum += 1;
            }
        }
    }
    


    for(int i = 0;i < TotalNodeNumber; i++){
        KA_B[i] = 0.0;
        KA_B[i] = KA[i] - b[i];

        double L = KA_B[i] * KA_B[i]; 
        //TmpL += L;

        if(flag[i] == 1){
            TmpWL += L;
        }
        else{
            TmpNL += L;
        }

    }

    WLoss = local_iron_weight * TmpWL / WNum;    
    NLoss = TmpNL / (TotalNodeNumber - WNum);

    Loss  = WLoss + NLoss;

    
    for (int k = 0; k < TotalNodeNumber; k++){
        double TmpDLDAW = 0.0;
        double TmpDLDAN = 0.0;

        for (int i = 0; i < TotalNodeNumber; i++){
            if(flag[i] == 1){
                TmpDLDAW += KA_B[i] * K.get(i,k);
            }
            else{
                TmpDLDAN += KA_B[i] * K.get(i,k);
            }
        }

        DLDA[k] = 2.0 * local_iron_weight / WNum * TmpDLDAW + 2.0 / (TotalNodeNumber - WNum) * TmpDLDAN; 

    }

    delete[] b;
    delete[] KA;
    delete[] KA_B;
    delete[] S;
    delete[] delta;
    delete[] flag;
}

void cal_matrix::read_mesh1(const char* filename, double** node, int** element, int numnode, int numele){
    int n = 0;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    int tmp0 = 0;
    int tmp1 = 0;
    int m = 0;
    int tmp2 = 0;
    int a0 = 0;
    int a1 = 0;
    int a2 = 0;
    char buf[10];

    FILE* fp;
    fp = fopen(filename, "r");
    if(fp == NULL){
        cout << "fail open file in read_mesh1" << endl;
        exit(1);
    }

    //2行読み飛ばし
    fgets(buf, sizeof(buf), fp);
    fscanf(fp, "%d\n", &n);

    for(int i=0;i<numnode;i++){
        if(fscanf(fp, "%d %lf %lf %lf\n", &n, &x, &y, &z) >0){
            node[i][0] = x;
            node[i][1] = y;
            node[i][2] = z;
        }
    }

    //3行読み飛ばし
    fgets(buf, sizeof(buf), fp);
    fgets(buf, sizeof(buf), fp);
    fscanf(fp, "%d\n", &n);
    int coiln = 0;
    int airn = 0;
    for(int i=0;i<numele;i++){
        if(fscanf(fp, "%d %d %d %d %d %d %d %d\n", &n, &tmp0, &m, &tmp1, &tmp2, &a0, &a1, &a2) >0){
            element[i][0] = a0-1;
            element[i][1] = a1-1;
            element[i][2] = a2-1;
        }
    }
    fclose(fp);
}

void cal_matrix::GetBoundNode(double** node, vector<int>& BounNode){
    for(int i = 0; i < TotalNodeNumber; i++) {
        double x = node[i][0];
        double y = node[i][1];
        if(x < 0 + 1e-8 || x > 800*m - 1e-8 || y > 800*m - 1e-8) {
            BounNode.push_back(i);
        }
    }
}

void cal_matrix::CalDelta(double* delta, int* material){
    for(int ele = 0; ele < TotalElementNumber; ele++) {
        int Material = material[ele];
        int e[3] = {ElementData[ele][0], ElementData[ele][1], ElementData[ele][2]};

        double c[3] = {0, 0, 0};
        double d[3] = {0, 0, 0};
        for(int i = 0; i < 3; i++) {
            int j = (i+1) % 3;
            int k = (i+2) % 3;
            c[i] = NodeData[e[j]][1] - NodeData[e[k]][1];
            d[i] = NodeData[e[k]][0] - NodeData[e[j]][0];
        }

        delta[ele] = 0.5 * (c[0]*d[1] - c[1]*d[0]);
        if(delta[ele] < 0.0 || delta[ele] == 0.0) {
            printf("要素面積がゼロです.\n");
            exit(EXIT_FAILURE);
        }
    }
}

void cal_matrix::CalS(double (*S)[3][3], double* delta, int* material){
    for(int ele = 0; ele < TotalElementNumber; ele++){
        // cout << ele << endl;
        
        int Material = material[ele];
        int e[3] = {ElementData[ele][0], ElementData[ele][1], ElementData[ele][2]};

        double c[3] = {0, 0, 0};
        double d[3] = {0, 0, 0};

        for(int i = 0; i < 3; i++) {
            int j = (i+1) % 3;
            int k = (i+2) % 3;
            c[i] = NodeData[e[j]][1] - NodeData[e[k]][1];
            d[i] = NodeData[e[k]][0] - NodeData[e[j]][0];
        }
        
        for(int i = 0; i < 3; i++) {
            for(int j = 0; j < 3; j++) {
                S[ele][i][j] = 0.25 * (c[i]*c[j] + d[i]*d[j]) / delta[ele];
            }
        }
    }
}

double cal_matrix::GetNyu(int Material){
    if(Material == ironNumber) {
        return nyu_iron/NuStar;
    }
    else{
        return nyu_air/NuStar;
    }
}

double* cal_matrix::RetDLDA(){
    return DLDA;
}

double cal_matrix::RetLoss(){
    return Loss;
}

double cal_matrix::RetWLoss(){
    return WLoss;
}

double cal_matrix::RetNLoss(){
    return NLoss;
}