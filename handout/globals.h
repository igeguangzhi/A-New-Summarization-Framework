//
// Created by admin on 2024/9/15.
//

#ifndef MAIN_CPP_GLOBALS_H
#define MAIN_CPP_GLOBALS_H




typedef unsigned  char sax_type;
typedef double ts_type;
typedef unsigned long long file_position_type;
typedef unsigned long long root_mask_type;
typedef double indicator_type;


int t_80=0;
int f_80=0;
int t_90=0;
int f_90=0;
int t_less=0;
int f_less=0;



#include <ctime>
#include <stdlib.h>
#include <iostream>
#include <cstring>
#include <vector>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <chrono>
#include <map>
#include <iostream>
#include <fstream>
#include <queue>
#include <filesystem> //c++17
#include <random>
#include <array>
#include <set>
//#include "Eigen/Dense"

#include "sax_breakpoints.h"

// include input and output archivers
#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>

// include this header to serialize vectors
#include <boost/serialization/vector.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/binary_iarchive.hpp>
#include <boost/serialization/string.hpp>






#define min2(x,y) ((x)<(y)?(x):(y))
#define max2(x,y) ((x)>(y)?(x):(y))
#define File_Separator '/'
#define TOTOAL_MEM 128*1024*1024*1024LL
#define BUFFER_MEM 50*1024*1024*1024LL
#define BIG_INT 1000000;
#define RESERVED_VECTOR_SIZE 8192 //为每个file buffer 中的 vector 预留的size
#define MAX_DOUBLE_STR_LENGTH 7
#define MAX_SEGLENGTH_STR 2





//#define PLANNER_DEBUG
#ifdef PLANNER_DEBUG
#define D(x) (x)
#else
#define D(x) do{}while(false)
#endif

#ifdef BENCH_MARK
#define BENCH(x) (x)
#else
#define BENCH(x) do{}while(false)
#endif

using namespace std;
const static double DOUBLE_MAX_VALUE=1e20;
const static double DOUBLE_Min_VALUE=-1e20;



class F{
    public:
        static string Date(){
            time_t now = time(0);    char* dt = ctime(&now);
            string ret(dt);
            ret= ret.substr(0, ret.length()-1);
            return ret;
        }

//@brief: 指定单个或多个分隔符（单个字符）分割字符串
//@param: src 原字符串；delimiter 单个或多个分隔符（单个字符）
    static vector<string> splitStr(const string& src, const string delimiter) {
        std::vector<string> retStrs;

        // 入参检查
        // 1.原字符串为空返回空 vector
        if (src == "") {
            return retStrs;
        }
        // 2.分隔符为空返回单个元素为原字符串的 vector
        if (delimiter == "") {
            retStrs.push_back(src);
            return retStrs;
        }

        string::size_type startPos = 0;
        auto index = src.find_first_of(delimiter);
        while (index != string::npos) {
            auto str = src.substr(startPos, index - startPos);
            if (str != "") {
                retStrs.push_back(str);
            }
            startPos = index + 1;
            index = src.find_first_of(delimiter, startPos);
        }
        // 取最后一个子串
        auto str = src.substr(startPos);
        if (str != "") {
            retStrs.push_back(str);
        }

        return retStrs;
    }


    static double euclideanDist(vector<double>& ts_1, vector<double>& ts_2) {
        double sum = 0;
        int size=ts_1.size();
        for (int i = 0; i < size; i++) {
            double dp = ts_1[i] - ts_2[i];
            sum += dp * dp;
        }
        return sqrt(sum);
    }


    static void get_mu_short_std_list_according_to_idx(vector<vector<bool>>& arrange, vector<double>& ts, vector<double> &avg, vector<double>& std_short, vector<int>& length,vector<int>& short_length ){
        int ts_len=ts.size();
        int K=arrange.size();

        vector<double> std;
        avg.resize(arrange.size()); std.resize(arrange.size()); length.resize(arrange.size());
        for (int i=0;i<K;i++){
            double ex=0;         double ex2=0;          int cnt=0;
            for (int j=0; j < ts_len; j++){
                if (arrange[i][j]){
                    ex+=ts[j];
                    ex2+=ts[j]*ts[j];
                    cnt++;
                }
            }
            avg.at(i)=ex/cnt;
            double tmp=ex2/cnt-avg[i]*avg[i];
            if(tmp<0) tmp=0;
            std.at(i)=sqrt(tmp);
            length.at(i)=cnt;
        }

        //TODO sax short sereis 被固定为长度4
        for (int i=0;i<4;i++){
            double sum_std=0;
            sum_std+=std.at(4*i+0)*length.at(4*i+0);
            sum_std+=std.at(4*i+1)*length.at(4*i+1);
            sum_std+=std.at(4*i+2)*length.at(4*i+2);
            sum_std+=std.at(4*i+3)*length.at(4*i+3);
            int sum_length=length.at(4*i+0)+length.at(4*i+1)+length.at(4*i+2)+length.at(4*i+3);
            std_short.emplace_back(sum_std/sum_length);
            short_length.emplace_back(sum_length);
        }
    }


    //检查mask 是否符合编码规范，否则的话直接退出程序
    static void check(vector<vector<bool>>& mask){
        int k=mask.size();
        int ts_length=mask.at(0).size();

        for (int i=0;i<k;i++){
            if (mask.at(i).size()!=ts_length){
                cout<<"length of mask is worng!!"<<endl;
                exit(4);
            }
        }

        vector<int> count=vector<int>(ts_length,0);
        for (int i=0;i<k;i++){
            for (int j=0;j<ts_length;j++){
                if (mask.at(i).at(j)){
                    count.at(j)++;
                }
            }
        }

        for (int i=0;i<k;i++){
            int cnt=0;
            for (int j=0;j<ts_length;j++){
                if ( mask.at(i).at(j)) cnt++;
            }
            if (cnt==0){
                cout<<"a segment is empty!"<<endl;
                exit(4);
            }
        }

        for (int i=0;i<ts_length;i++){
            if (count.at(i)!=1){
                cout<<"the arrangement of mask is worng!!"<<endl;
                exit(4);
            }
        }
        return;
    }

};

//
class My_timer{
public:

    bool start_valid=false;//start 是否是有效的开始时间
    double current_sum=0; //当前记录所得全部时间
    std::chrono::time_point<std::chrono::high_resolution_clock>   current_start;
    std::chrono::time_point<std::chrono::high_resolution_clock>   current_end;

    std::chrono::time_point<std::chrono::high_resolution_clock>  t(){
        auto time = std::chrono::high_resolution_clock::now();
        return time;
    }

    void clear(){
        this->suspend();
        current_sum=0;
        start_valid=false;
    }

    void suspend(){
        if (start_valid){
            current_end=t();
            std::chrono::duration<double> diff = current_end-current_start;
            current_sum+=diff.count();
        }
        start_valid=false;
        //否则的话start 没有意义

    }

    void resume(){
        current_start=t();
        start_valid=true;
    }

    double getTime(){
        return current_sum;
    }




};

//全局变量
int global_ts_count;
int global_ts_length;
int global_query_count;
int GlobalNodeID; //本来应该是staitc，奈何序列化有问题
int PAM_BETTER_COUNT;
double sum_tigntness_baseline;
double sum_tightness_propsed;
int dist_count;
double sum_totalOBJ_func;
double sum_baseline_obj;
double sum_dist_2;
double sum_base_dist_2;
double sum_real_dist_2;
std::default_random_engine engine; //引擎
//engine.seed(std::chrono::system_clock::now().time_since_epoch().importance());
std::normal_distribution<double> normal(0, 1); //均值, 方差

int global_advnaced_tree_purn_count;
int global_sax_purn_count;
int we_are_better_count;
int global_my_final_count;
int global_base_purn_count;

int tight_dist_count=800;

double sum_min_obj;
double sum_my_min_tlb;
double sum_base_min_tlb;
int imporved_dist_count;
int pride_count;
double fuck_value;
long long byte_used;


bool flag_my_method=false;
//主要区别是会导致建树的时候索引不一样

//used in sax
int global_sax_max_leaf_count=64;
int global_sax_length=16;
int global_short_sax_length=4;
int global_ts_cont_per_node_threashold=1000;
int global_max_save_count=800;
vector<short> global_sax_points;
vector<short> global_short_sax_points;
vector<short> global_secondary_sax_points;
vector<short> global_secondary_short_sax_points;

vector<vector<vector<double>>> global_list;


vector<int> node_puring_count=vector<int>(20,0);
vector<int> node_count=vector<int>(20,0);


class AbstractSplitPolicy;
vector<AbstractSplitPolicy*> nodeSegmentSplitPolicies= vector<AbstractSplitPolicy*>(2);

vector<double> NN_series;
string indexPath; //todo 高性能序列化，避免存储

vector<double> true_min_dist;
vector<long long> true_min_pos;
vector<double> tree_min_dist;
double average_rank;
int current_cnt;


using namespace::std;

typedef struct Point{
    vector<bool> X;
    int cluster=0;

    Point( vector<bool> A,int num){
        X=A;
        cluster=num;
    }
}Point_bool;

template<class T>
struct Str_T {
    T data;
    int order;
};


template <class T>
bool cmp(T a, T b) {
    return a.data < b.data; //如果是从小到大，将">"变成“<”即可，但是默认的就是升序排列
}


struct ARRANGEMENT{ //order+length 可以唯一标识 arrangement
    vector<int> order; //排序
    vector<int> start; //
    vector<int> end; //
    vector<int> length; //每个 segment 的长度
    vector<bool> order_binary; //二进制的东西
    vector<int> devpoints_insequence;
};



typedef struct PP{
    ARRANGEMENT ARR;
    int cluster=0;
    double dist_to_center=1e20;
    int cluster_2nd=-1;
    double dist_to_center_2nd=1e20;
    int id=-1;
    PP(ARRANGEMENT A, int num,int id){
        ARR=A;
        cluster=num;
        this->id=id;

    }

    PP(int num,int id){
        cluster=num;
        this->id=id;
    }
}Point_ARR;




#endif //MAIN_CPP_GLOBALS_H
