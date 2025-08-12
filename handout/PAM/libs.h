//
// Created by tonychao on 2021/7/1.
//

#ifndef WEIGHTED_LIBS_H
#define WEIGHTED_LIBS_H
using namespace::std;

#define  EPS 1e-10

#include <iostream>
#include <math.h>
#include <vector>
#include <chrono>
#include <random>

#include <boost/multiprecision/cpp_dec_float.hpp>
#include <boost/math/special_functions/gamma.hpp>

typedef   boost::multiprecision::cpp_dec_float_100 H_float;

typedef struct {
    H_float data;
    int order;
}Str_H;






void calculate_mu_std(long double * S, unsigned long long start_pos, unsigned long long end_pos,long double * mu, long double * sigma);


void calculate_mu_std_2_HP(H_float * S, unsigned long long start_pos, unsigned long long end_pos,H_float * mu, H_float* sigma);

void calculate_mu_std_2(long double * S, unsigned long long start_pos, unsigned long long end_pos,long double * mu, long double * sigma);


long double weighted_ED_2(vector<long double>&A, vector<long double>&B, vector<long double>& w);


long double ED_2(vector<long double>&A, vector<long double>&B);

template <class T>
vector<T> random_vector(double max, int length);

vector<long double> random_vector_normal(double max, int length);

void scale_to_U(vector<long double >&a, long double U, long double max);

vector<H_float>X_HP(vector<long double> S);

vector<long double>X(vector<long double> S);

vector<H_float>Q_HP(vector<long double> S,vector<H_float> W);

vector<long double>Q(vector<long double> S,vector<long double> w);

H_float sin_n_(H_float x,int n);

H_float mySIN(H_float x);

H_float myCOS(H_float x);

vector<long double> lb(vector<long double> &a, vector<long double> &b, vector<long double> &w);

void scale_W(vector<long double>& W, double fax);


//binarylzed
vector<bool> order_to_binary(int segment_number, vector<int>& order);


//检查结果错误与否
template <class T>
void check_valid(T real_dist, T lb, string message){
    if (real_dist*(1+EPS)<lb){
        cout<<"wrong LB!!!"<<endl;
        cout<<lb/real_dist<<"\t"<<lb-real_dist<<endl;
        cout<<message<<endl;
        exit(4);
    }
}

template <class T>
void calculate_mu_std(T * S, unsigned long long start_pos, unsigned long long end_pos,T * mu, T * sigma){ //包括前面但是不包括后面
    T ex = 0L;
    T ex2 = 0L;
    int w=end_pos-start_pos;
    for (int i = start_pos  ; i <end_pos; i++) {
        ex += S[i];
        ex2 += S[i] * S[i];
    }

    //如果方差算出来小于0，只可能是因为数据误差所致
    *mu= ex / w;
    *sigma = ex2 / w;
    T tmp=*sigma - *mu * *mu;
    if (tmp>0){
        *sigma = sqrt(tmp);
    } else{
        *sigma=0;
    }
    return;
}

template <class T>
void calculate_mu_std_2F(T * S, int_fast32_t start_pos, int_fast32_t end_pos, T * mu, T * sigma_2){ //包括前面但是不包括后面
    T ex = 0L;
    T ex2 = 0L;
    int w=end_pos-start_pos;
    for (int_fast32_t i = start_pos; i <end_pos; i++) {
        ex += S[i];
        ex2 += S[i] * S[i];
    }

    //如果方差算出来小于0，只可能是因为数据误差所致
    *mu= ex / w;    *sigma_2 = ex2 / w;
    T tmp=*sigma_2 - *mu * *mu;
    if (tmp>0){//*sigma_2=*sigma_2;
        *sigma_2 = tmp;
    } else{
        *sigma_2=0;
    }
    return;
}




// the return type is always long double
//默认将没有除尽的都放在最后一个seg
template <class T>
long double PAA_T(int n, vector<T> &A, vector<T> &B){
    int series_length=A.size();
    int seg_length= series_length / n;
    int last_seg_length= seg_length + series_length - n * seg_length;
    T mu1,mu2,sigma1,sigma2;
    T dist_2=0;
    for(int i=0;i<n-1;i++){
        int start_pos=seg_length*i;
        int end_pos=seg_length*(i+1);//不含

        calculate_mu_std<T>(&A[0],start_pos,end_pos,&mu1,&sigma1);
        calculate_mu_std<T>(&B[0],start_pos,end_pos,&mu2,&sigma2);
        dist_2+=(mu1-mu2)*(mu1-mu2)*seg_length;
    }

    //最后一节
    int start_pos=series_length-last_seg_length;
    int end_pos=series_length;//不含
    calculate_mu_std<T>(&A[0],start_pos,end_pos,&mu1,&sigma1);
    calculate_mu_std<T>(&B[0],start_pos,end_pos,&mu2,&sigma2);
    dist_2+=(mu1-mu2)*(mu1-mu2)*last_seg_length;

    return (long double)sqrt(dist_2);
}


//计算cos序列能够获得的最小方差
template <class T>
T estimate_max_sigma_cos_part(int length , long double U){
    T min=cos(U);
    T sigma_2=0; T sum_=0; T sum_2=0;
    if (length%2==0) {//如果长度是偶数的话，那么方差最大的序列就是一半min，一半1

        for (int i = 0; i < length / 2; i++) {
            sum_ += 1;
            sum_ += min;

            sum_2 += 1;
            sum_2 += min * min;
        }
        sigma_2 = sum_2/length - sum_/length * sum_/length;
    }
    else{//TODO 这一公式在数学上尚未被证明
        for (int i = 0; i < length / 2; i++) {
            sum_ += 1;
            sum_ += min;

            sum_2 += 1;
            sum_2 += min * min;
        }
        sum_+=1;
        sum_2+=1;
        sigma_2 = sum_2/length - sum_/length * sum_/length;
        //cout<<"note that we only applies to  the cases that the length is odd"<<endl;

    }

    long double t=(long double )sqrt(sigma_2);
    return sqrt(sigma_2);
}



template <class T>
long double PAA_with_bound_U_T(int n, vector<T> &A, vector<T> &B,long double U){

    auto a=estimate_max_sigma_cos_part<H_float>(100,U);
    //cout<<a<<endl;

    int series_length=A.size();
    int seg_length= series_length / n;
    int last_seg_length= seg_length + series_length - n * seg_length;
    T mu1,mu2,sigma1,sigma2;
    T dist_2=0;
    for(int i=0;i<n-1;i++){
        int start_pos=seg_length*i;
        int end_pos=seg_length*(i+1);//不含

        calculate_mu_std<T>(&A[0],start_pos,end_pos,&mu1,&sigma1);
        calculate_mu_std<T>(&B[0],start_pos,end_pos,&mu2,&sigma2);
        dist_2+=(mu1-mu2)*(mu1-mu2)*seg_length;
        T sigma_max=estimate_max_sigma_cos_part<T>(seg_length,U);
        if (sigma2>sigma_max){
            dist_2+=(sigma2-sigma_max)*(sigma2-sigma_max)*seg_length;
        }
    }

    //最后一节
    int start_pos=series_length-last_seg_length;
    int end_pos=series_length;//不含
    calculate_mu_std<T>(&A[0],start_pos,end_pos,&mu1,&sigma1);
    calculate_mu_std<T>(&B[0],start_pos,end_pos,&mu2,&sigma2);
    dist_2+=(mu1-mu2)*(mu1-mu2)*last_seg_length;

    T sigma_max=estimate_max_sigma_cos_part<T>(last_seg_length,U);
    if (sigma2>sigma_max){
        dist_2+=(sigma2-sigma_max)*(sigma2-sigma_max)*last_seg_length;
    }

    return (long double)sqrt(dist_2);
}


// the return type is always long double
template <class T>
T EPAA_T(int n, vector<T> &A, vector<T> &B){
    int series_length=A.size();
    int seg_length= series_length / n;
    int last_seg_length= seg_length + series_length - n * seg_length;
    T mu1,mu2,sigma1,sigma2;
    T dist_2=0;
    for(int i=0;i<n-1;i++){
        int start_pos=seg_length*i;
        int end_pos=seg_length*(i+1);//不含
        calculate_mu_std<T>(&A[0],start_pos,end_pos,&mu1,&sigma1);
        calculate_mu_std<T>(&B[0],start_pos,end_pos,&mu2,&sigma2);
        dist_2+=((mu1-mu2)*(mu1-mu2)+(sigma1-sigma2)*(sigma1-sigma2))*seg_length;
    }

    //最后一节
    int start_pos=series_length-last_seg_length;
    int end_pos=series_length;//不含
    calculate_mu_std<T>(&A[0],start_pos,end_pos,&mu1,&sigma1);
    calculate_mu_std<T>(&B[0],start_pos,end_pos,&mu2,&sigma2);
    dist_2+=((mu1-mu2)*(mu1-mu2)+(sigma1-sigma2)*(sigma1-sigma2))*last_seg_length;
    return sqrt(dist_2);
}



//
template <class T>
vector<T> base_data( vector<vector<T>>& data_set){
    if (data_set.size()==0){
        auto sum=vector<T>(1,-1);
        return sum;
        cout<<"an empty group!"<<endl;
    }
    auto sum=vector<T>(data_set.at(0).size(),0);
    for (int i=0;i<data_set.size();i++){
        for (int j=0;j<data_set.at(0).size();j++){
            sum.at(j)+=data_set.at(i).at(j);
        }
    }

    for (int j=0;j<data_set.at(0).size();j++){
        sum.at(j)/=data_set.size();
    }

    return sum;
}


template <class T>
vector<T> minus__( vector<T>& A,vector<T>& B){
    auto ret=vector<T>(A.size(),0);
    for (int i=0;i<A.size();i++){
        ret.at(i)=A.at(i)-B.at(i);
    }
    return ret;
}






#endif //WEIGHTED_LIBS_H
