#include "magic.h"

class cal_matrix{
    private:
        int TotalNodeNumber;
        int TotalElementNumber;
        double Loss;
        double NLoss;
        double WLoss;

        double* predict_a;
        double* DLDA;

        double** NodeData;
        int** ElementData;

        void read_mesh1(const char* fn, double** node, int** element, int numnode, int numele);
        void GetBoundNode(double** NodaData, vector<int>& BoundNode);
        void CalDelta(double* delta, int* material);
        void CalS(double (*S)[3][3], double* delta, int* material);
        
        double GetNyu(int Material);
    public:
        cal_matrix(int totalnodenumber,int totalelementnumber);
        ~cal_matrix();

        void cal(int epoch,double* predict_a,int* material,vector<int>& iron_index);
        double  RetLoss();
        double  RetNLoss();
        double  RetWLoss();
        double* RetDLDA();
};