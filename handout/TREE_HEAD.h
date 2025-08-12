//
// Created by admin on 2024/9/15.
//
#include <CZMUTLI.h>
#include "globals.h"
#include "ARRA.h"
#ifndef MAIN_CPP_TREE_HEAD_H
#define MAIN_CPP_TREE_HEAD_H


class TREE_HEAD{
public:
    static  vector<vector<vector<bool>>> calcualte_matrix;
    static vector<int> importance;
    static int ts_length;
   // static vector<int> originalID;
    static int id;
    static vector<int> birthday;
    static int time;

    static int regi(vector<vector<bool>>& new_regist){
        calcualte_matrix.emplace_back(new_regist);
        importance.emplace_back(0);
        birthday.emplace_back(time);
        //originalID.emplace_back(id);
        id++;
        return  calcualte_matrix.size()-1;
    }



    static int regi(ARRANGEMENT ARR){
       vector<int> order= ARR.order;
       vector<vector<bool>> mask= vector<vector<bool>>(ARR.start.size(),vector<bool>(ts_length,false));
       for (int i=0;i<ARR.start.size();i++){
           for (int j=ARR.start.at(i);j<=ARR.end.at(i);j++){
               mask.at(i).at(order.at(j))=true;
               //cout<< i <<" "<<order.at(j)<<endl;
           }
       }

       return regi(mask);
    }


    static int regi(vector<double>& ts,int seg_cont){
        auto arra=  ARRA::get_arrangement_FIXED_SEGMENTS(ts,seg_cont );
        return regi(arra);

    }

    static int regi_not_fix(vector<double>& ts, int seg_cont ){
        auto arra=  ARRA::get_arrangement_GREEDY_DEEP_OPT_FIX(ts,seg_cont );
        return regi(arra);
    }


    static int regi_not_perm(vector<double>& ts, int seg_cont ){
        auto arra=  ARRA::get_arrangement_DP_no_permautation(ts,seg_cont );
        return regi(arra);
    }


    //
    static void get_mu_std_list_according_to_idx(int idx, vector<double>& ts, vector<double> &avg, vector<double>& std, vector<int>& length ){
        auto arrange=calcualte_matrix.at(idx);
        avg.resize(arrange.size()); std.resize(arrange.size()); length.resize(arrange.size());
        for (int i=0;i<arrange.size();i++){
            double ex=0;
            double ex2=0;
            int cnt=0;
            for (int j=0;j<ts_length;j++){
                if (arrange.at(i).at(j)){
                    ex+=ts.at(j);
                    ex2+=ts.at(j)*ts.at(j);
                    cnt++;
                }
            }
            avg.at(i)=ex/cnt;
            double tmp=ex2/cnt-avg.at(i)*avg.at(i);
            if(tmp<0) tmp=0;
            std.at(i)=sqrt(tmp);
            length.at(i)=cnt;
        }
    }

    static void get_mu_std_list_according_to_idx(vector<vector<bool>>& arrange, vector<double>& ts, vector<double> &avg, vector<double>& std, vector<int>& length ){
        int size=ts.size();
        avg.resize(arrange.size()); std.resize(arrange.size()); length.resize(arrange.size());
        for (int i=0;i<arrange.size();i++){
            double ex=0;
            double ex2=0;
            int cnt=0;
            for (int j=0;j<size;j++){
                if (arrange.at(i).at(j)){
                    ex+=ts.at(j);
                    ex2+=ts.at(j)*ts.at(j);
                    cnt++;
                }
            }
            avg.at(i)=ex/cnt;
            double tmp=ex2/cnt-avg.at(i)*avg.at(i);
            if(tmp<0) tmp=0;
            std.at(i)=sqrt(tmp);
            length.at(i)=cnt;
        }
    }









    static double OBJ_noramlize(int idx, vector<double>& ts ){
        vector<double> std; vector<double> avg; vector<int> length;
        get_mu_std_list_according_to_idx(idx, ts, avg, std, length);

        double  mu; double std_;
        CalcUtil::calculate_mu_std<double>(&(ts[0]),0,ts.size(),&mu,&std_);
        double OBJ=ts.size()*std_*std_;
        for (int i=0;i<avg.size();i++){
            OBJ-=(avg.at(i)-mu)*(avg.at(i)-mu)*length.at(i);
        }
        return  OBJ;
    }

    static int get_best_idx(vector<double>& ts){
        double min_obj=DOUBLE_MAX_VALUE;
        double  min_idx=-1;
        for(int  idx=0;idx<calcualte_matrix.size();idx++){
            double tmp=OBJ_noramlize(idx,ts);

            vector<double> avgQ;
            vector<double> stdQ;
            vector<int> length2;
            TREE_HEAD::get_mu_std_list_according_to_idx(idx, ts, avgQ, stdQ, length2);

            double ex=0;
            double ex2=0;
            for (auto nu:length2){
                ex+=nu;
                ex2+=nu*nu;
           //     cout<<nu<<" ";
            }
            double t=ex2/length2.size()-pow(ex/length2.size(),2);
            if (t>0){
                t=sqrt(t);
            }
            else{
                t=0;
            }
            tmp+=t;

            if (min_obj>tmp){
                min_obj=tmp;
                min_idx=idx;
            }

        }

        return min_idx;
    }

    static int get_best_idx_but_not_all(vector<double>& ts,int not_cmp){
        double min_obj=DOUBLE_MAX_VALUE;
        double  min_idx=-1;
        for(int  idx=0;idx<calcualte_matrix.size();idx++){//默认第0个不使// 用
            if (idx==not_cmp){
                continue;
            }
            double tmp=OBJ_noramlize(idx,ts);

            vector<double> avgQ;
            vector<double> stdQ;
            vector<int> length2;
            TREE_HEAD::get_mu_std_list_according_to_idx(idx, ts, avgQ, stdQ, length2);

            double ex=0;
            double ex2=0;
            for (auto nu:length2){
                ex+=nu;
                ex2+=nu*nu;

            }
            double t=ex2/length2.size()-pow(ex/length2.size(),2);
            if (t>0){
                t=sqrt(t);
            }
            else{
                t=0;
            }
            tmp+=t;


            if (min_obj>tmp){
                min_obj=tmp;
                min_idx=idx;
            }

        }

        return min_idx;
    }



    static void add_count(int idx){
        importance.at(idx)++;
    }

    static void clear(){
        for (int i=1;i<calcualte_matrix.size();i++){
            int age= time-birthday.at(i);
            int min_all_count=age/10000;
            if (importance.at(i)<min_all_count){
                birthday.erase(birthday.begin()+i);
                importance.erase(importance.begin()+i);
                calcualte_matrix.erase(calcualte_matrix.begin()+i);
                i--;
            }
        }

        cout<<"time now: "<< time<<"  points remains:"<<importance.size()<<endl;
    }

    static void clear(int cnt){
        for (int i=1;i<calcualte_matrix.size();i++){

            if (importance.at(i)<cnt){
                birthday.erase(birthday.begin()+i);
                importance.erase(importance.begin()+i);
                calcualte_matrix.erase(calcualte_matrix.begin()+i);
                i--;
            }
        }
    }


    static void print_arrangement(int i){
        F::check(calcualte_matrix.at(i));
        auto list=calcualte_matrix.at(i);
        int index_budget=list.size();

        for (int k=0;k<index_budget;k++){
            int cnt=0;
            for (int i=0; i<list.at(0).size();i++){

                if (list.at(k).at(i)){
                    cnt++;
                    cout<<i <<" ";
                }
            }
            cout<<"##"<<cnt<<"##"<<endl;
        }



    }


    static void clear_to(int budget){
        int cnt=2;
        while (calcualte_matrix.size()>budget){
            clear(cnt);
            cnt++;
        }
    }

    static double new_dist(vector<double>&ts, vector<double>& query){
        int ret=0;
        int idx= get_best_idx(ts);
        return new_dist(ts,  query,  idx);
    }



    static double dist_EPAA(vector<double>&ts, vector<double>& query, int idx,bool flag_use_std=false){
        vector<double>avg_ts; vector<double> std_ts; vector<int>length;
        get_mu_std_list_according_to_idx(idx,ts,avg_ts,std_ts,length);

        vector<double>avgQ; vector<double>stdQ; vector<int>length2;
        get_mu_std_list_according_to_idx(idx,query,avgQ,stdQ,length2);

        double sum_m=0; double sum_s=0;
        for (int i=0;i<avgQ.size();i++){
            sum_m+=(pow(avgQ.at(i)-avg_ts.at(i),2))*length.at(i);
        }

        auto tmp = vector<vector<double>>();
        tmp.emplace_back(ts);


        double sum_s_every=0;
        for (int i=0;i<stdQ.size();i++){
            sum_s_every+=(pow(stdQ.at(i)-std_ts.at(i),2))*length.at(i);
        }

         return sqrt(sum_m+sum_s_every);

    }



    static double dist_FPAA(vector<double>&ts, vector<double>& query, int idx,int new_std_cnt){
        vector<double>avg_ts; vector<double> std_ts; vector<int>length;
        get_mu_std_list_according_to_idx(idx,ts,avg_ts,std_ts,length);

        vector<double>avgQ; vector<double>stdQ; vector<int>length2;
        get_mu_std_list_according_to_idx(idx,query,avgQ,stdQ,length2);

        double sum_m=0; double sum_s=0;
        for (int i=0;i<avgQ.size();i++){
            sum_m+=(pow(avgQ.at(i)-avg_ts.at(i),2))*length.at(i);
        }

        auto tmp = vector<vector<double>>();
        tmp.emplace_back(ts);


        double sum_s_every=0;

        vector<double> New_std=vector<double>(new_std_cnt,0);
        vector<double> New_std_Q=vector<double>(new_std_cnt,0);
        vector<int> new_length=vector<int>(new_std_cnt,0);

        int size=length.size();
        int seg_size=size/new_std_cnt;

        for (int i=0;i<size;i++){
            int new_idx=i/seg_size;
            New_std.at(new_idx)+=length.at(i)*std_ts.at(i);
            New_std_Q.at(new_idx)+=length.at(i)*stdQ.at(i);
            new_length.at(new_idx)+=length.at(i);
        }

        for (int i=0;i<new_length.size();i++){
            New_std.at(i)/=new_length.at(i);
            New_std_Q.at(i)/=new_length.at(i);
            sum_s_every+=pow(New_std_Q.at(i)-New_std.at(i),2)*new_length.at(i);
        }

        return sqrt(sum_m+sum_s_every);



    }





    static double new_dist(vector<double>&ts, vector<double>& query, int idx,bool flag_use_std=false){
        vector<double>avg_ts; vector<double> std_ts; vector<int>length;
        get_mu_std_list_according_to_idx(idx,ts,avg_ts,std_ts,length);

        vector<double>avgQ; vector<double>stdQ; vector<int>length2;
        get_mu_std_list_according_to_idx(idx,query,avgQ,stdQ,length2);

        double sum_m=0; double sum_s=0;
        for (int i=0;i<avgQ.size();i++){
            sum_m+=(pow(avgQ.at(i)-avg_ts.at(i),2))*length.at(i);
        }

        auto tmp = vector<vector<double>>();
        tmp.emplace_back(ts);
        double base_line_dist = CZMUTIUL::minDist2node_BASELINE(query, tmp, length.size());

        double avg_std_ts=0; double avg_std_Q=0;
        for (int i=0;i<length.size();i++){
            avg_std_ts+=std_ts.at(i)*length.at(i);
            avg_std_Q+=stdQ.at(i)*length.at(i);
        }
        sum_s=(avg_std_Q-avg_std_ts)/query.size();
        sum_s=sum_s*sum_s*query.size();


        double sum_s_every=0;
        for (int i=0;i<stdQ.size();i++){
            sum_s_every+=(pow(stdQ.at(i)-std_ts.at(i),2))*length.at(i);
        }

       if (flag_use_std){
           return sqrt(sum_m+sum_s);
       } else{
           return sqrt(sum_m);
       }

    }

    static void clear_all(){
        TREE_HEAD::calcualte_matrix =vector<vector<vector<bool>>>();
       TREE_HEAD::importance=vector<int>();
     id=0;
        time=0;
       birthday=vector<int>();
    }


};
vector<vector<vector<bool>>> TREE_HEAD::calcualte_matrix =vector<vector<vector<bool>>>();
vector<int> TREE_HEAD::importance=vector<int>();
int TREE_HEAD::id=0;
int TREE_HEAD::time=0;
vector<int> TREE_HEAD::birthday=vector<int>();
int TREE_HEAD::ts_length=256;
#endif //MAIN_CPP_TREE_HEAD_H
