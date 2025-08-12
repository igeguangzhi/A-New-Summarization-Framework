//
// Created by admin on 2022/9/25.
//

#ifndef WEIGHTED_DIST_CACHE_H
#define WEIGHTED_DIST_CACHE_H
#include "globals.h"
#include "ARRA.h"

//缓存技术，用来缓存从x转移到y之后的距离开销
class Dist_chache{
public:
    vector<vector<float>>dist_pool;
    int x; int y;
    Dist_chache(long long  size){
        if (size>=100000){//原则上，chache的 大小应该不超过 100000*100000 =10G，在大数据上计算能力相当有限，因此需要通过抽样方法减少时间开销 ，空间开销不应该超过 80G (40G)
            cout<<"the data size is too big for pam, you should use sampling to remove the overhead!"<<endl;
            exit(-4);
        }
        dist_pool=vector<vector<float>>(size,vector<float>(size,-1));
        x=y=size;
    }

    Dist_chache(long long  x,long long  y){
        if (x*y>=10*1000*1000*1000LL){//原则上，chache的 大小应该不超过 100000*100000 =10G，在大数据上计算能力相当有限，因此需要通过抽样方法减少时间开销 ，空间开销不应该超过 80G (40G)
            cout<<"the data size is too big for pam, you should use sampling to remove the overhead!"<<endl;
            exit(-4);
        }
        dist_pool=vector<vector<float>>(x,vector<float>(y,-1));
        this->x=x; this->y=y;
    }

    //计算未经排序好的序列 的Obj的函数值 ，即对于X，使用其他点arrangement的开销是多少
    double cached_Obj_unsorted_by_id(vector<double>& X, int X_id, PP& A){ //o(d)
        //return  1;
        double dist=this->dist_pool.at(X_id).at(A.id);
        if (dist<0){  //TODO why it is so slow
            dist=ARRA::Obj_unsorted( X, A.ARR); //o(d)
            this->dist_pool[X_id][A.id]=dist;
        }
        return  dist;
    }

    //计算未经排序好的序列 的Obj的函数值 ，即对于X，使用其他点arrangement的开销是多少
    double cached_Obj_unsorted_by_index(vector<double>& X, int X_id, PP& A){ //o(d)
        //return  1;
        double dist=this->dist_pool.at(X_id).at(A.id);
        if (dist<0){
            dist=ARRA::Obj_unsorted( X, A.ARR); //o(d)
            this->dist_pool[X_id][A.id]=dist;
        }
        return  dist;
    }

};



#endif //WEIGHTED_DIST_CACHE_H
