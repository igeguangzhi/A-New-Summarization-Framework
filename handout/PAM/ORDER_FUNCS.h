//
// Created by admin on 2022/9/25.
//
#include "globals.h"
#ifndef WEIGHTED_ORDER_FUNCS_H
#define WEIGHTED_ORDER_FUNCS_H
class ORDER_FUNCS{
public:
    static vector<int> binary_to_order(int n,vector<bool>& binary){
        int series_length=binary.size()/n;
        vector<int>ret =vector<int>();
        for(int i=0;i<n;i++){
            for (int j=0;j<series_length;j++){
                int pos=i*series_length+j;
                if (binary.at(pos)){
                    ret.emplace_back(j);
                }
            }
        }
        return  ret;
    }



    //返回顺序，顺序从0开始，代表下角标
    template <class T>
    static vector<int> get_order_T_F(vector<T> &A){
        auto size =A.size();
        vector<Str_T<T>> sss=vector<Str_T<T>>(size);
        for (int i=0;i<size;i++){
            sss[i]=Str_T<T>{A[i], i};
        }
        sort(sss.begin(),sss.end(),cmp<Str_T<T>>);
        vector<int> order=vector<int>(size);
        for(int i=0;i<size;i++) {
            order[i]=sss[i].order;
        }
        return order;
    }


//返回一个有序的元素
    template <class T>
    static void set_by_order_T(vector<T> &A ,vector<T> &A_ordered,vector<int>& order){
        for(int i=0;i<A.size();i++){
            A_ordered.emplace_back(A.at(order.at(i)));
        }
        return;
    }

//返回一个有序的元素,约束是动态数组的空间大小必须事先准备好
    template <class T>
    static void set_by_order_T_F(vector<T> &A ,vector<T> &A_ordered,vector<int>& order){
        int_fast32_t size=A_ordered.size();
        for(int_fast32_t i=0;i<size;i++){
            A_ordered[i]=A[order[i]];
        }
        return;
    }


    template <class T>
    static int   find_opt_order(vector<vector<bool>>& order_collection,vector<bool>& opt_order,vector<T> A,int  n ){
        int min_index=0;
        double min_loss=1e100;
        for (int i=0;i<order_collection.size();i++){
            if (loss_huritic_measure<T>(opt_order,order_collection.at(i),A,n)<min_loss){
                min_loss=loss_huritic_measure<T>(opt_order,order_collection.at(i),A,n);
                min_index=i;
            }
        }
        return min_index;
    }

//距离度量
    template <class  T>
    static double loss_huritic_measure(vector<bool>& opt_order,vector<bool>& current_order,vector<T> A,int  n){
        auto A_opt=vector<T>(); auto A_current=vector<T>();
        auto tmp1=ORDER_FUNCS::binary_to_order(n,opt_order);
        auto tmp2=ORDER_FUNCS::binary_to_order(n,current_order);
        ORDER_FUNCS::set_by_order_T<T>(A,A_opt,tmp1);
        ORDER_FUNCS::set_by_order_T<T>(A,A_current,tmp2);
        double diff1=sigma_2(n,A_opt);
        double diff2=sigma_2(n,A_current);
        return -(diff1-diff2);
    }


};




#endif //WEIGHTED_ORDER_FUNCS_H
