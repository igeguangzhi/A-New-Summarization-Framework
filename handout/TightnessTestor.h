//
// Created by admin on 2024/9/15.
//
#include "globals.h"
#include "TREE_HEAD.h"
#include "DistTools.h"
#include "TimeSeriesAndDistUtil.h"
#ifndef MAIN_CPP_TIGHTNESSTESTOR_H
#define MAIN_CPP_TIGHTNESSTESTOR_H


class TIGHTNESSTESTER{
public:


    static vector<string> split(string &s, char a) {
        vector<string> res;
        string tmp;

        for(char i: s){
            if (i=='\0') break;
            if(i == a){
                if(!tmp.empty()) { res.emplace_back(tmp); tmp.clear();}
                continue;
            }
            tmp.push_back(i);
        }
        if(!tmp.empty()) res.emplace_back(tmp);
        return res;
    }




    static vector<vector<double>> read_text_matrix(const char * file_path){
        ifstream ifs(file_path, ios::in);
        if (!ifs.is_open()){
            cout<< file_path << "\t not open"<<endl;
            exit(4);
        }

        vector<vector<double>> ret_data=vector<vector<double>>();

        string tmp(500000, 0); //1M空间，防止不够用,实际上序列应该不超过 1000*10 长
        double  previous=-100;

        while(ifs.getline(&tmp[0], tmp.size())){
            auto line= vector<double>();
            vector<string> words = split(tmp, '\t');
            for (int i=0;i<words.size();i++){
                double f = stod(words.at(i));
                if (isnan(f) ){
                    cout<<"found NAN in input file, replace it with  previous value"<<endl;
                    f=previous;
                }
                previous=f;
                line.emplace_back(f);
            }
            ret_data.emplace_back(line);
            if (line.size()!=ret_data.at(0).size()){
                cout<<"ERROR , 序列不等长"<<endl;
            }
        }


        ifs.close();
        return ret_data;
    }

    static void only_use_tree_head(int seed,vector<vector<double>>tss){
        int cnt_=0; cnt_=min2(tss.size(),500);
        if (tss.size()==0) cnt_=1;
        int ts_count=1000;int ts_length=256; int base_seg_cnt=16; int sample_count=1; int query_count=cnt_;
        bool flag_set_mean= false; bool flag_print_query_avg= true; bool flag_oprint_order= true;

        TREE_HEAD::clear_all();
        if (!tss.empty()) ts_length=tss.at(0).size();
        TREE_HEAD::ts_length=ts_length;

        auto arrs =ARRA::get_several_segment(TREE_HEAD::ts_length,base_seg_cnt);

        if (tss.empty()){
            std::default_random_engine engine;
            engine.seed(seed);
            tss=vector<vector<double>>();
            std::normal_distribution<double> n(0, 1);
            for (long long i=0;i<ts_count;i++){
                double current=n(engine);
                vector<double> data=vector<double>();
                for (long long j=0;j<ts_length;j++){
                    double step =n(engine);
                    current+=step;
                    data.emplace_back(current);

                }
                CZMUTIUL::normalize(data);
                tss.emplace_back(data);
            }

        }

        else{
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            //减去均值
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }

        for(auto arr: arrs){
            TREE_HEAD::regi(arr);
        }

        double sum_improved=0;   double sum_original=0; double sum_total=0;
        for (int cnt=0;cnt<cnt_;cnt++){
            double before_obj= TREE_HEAD::OBJ_noramlize(0,tss.at(cnt));
            sum_original+=before_obj;
            double mean,std;
            calculate_mu_std<double>(&(tss[cnt][0]),0,tss.at(cnt).size(),&mean,&std);
            sum_total+=std*std*tss.at(0).size();
        }

        for (int cnt=0;cnt<cnt_;cnt++){
            TREE_HEAD::time++;
            int num= TREE_HEAD::regi_not_perm(tss.at(cnt),base_seg_cnt);
            TREE_HEAD::add_count(num);
            double obj=TREE_HEAD::OBJ_noramlize(num,tss.at(cnt));
            sum_improved+=obj;
        }

        double  object=(sum_original+sum_improved)/cnt_/2;
        cout<<"avg_obj_opt:"<< sum_improved/cnt_<<"\tavg_origin:\t"<<sum_original/cnt_<<"\tobject: " <<object<<endl;
        cout<<"normalized obj:"<<sum_original/sum_total<< "normalized obj:"<<sqrt(1-sum_original/sum_total)<<endl;


        for (int i=0;i<tss.size();i++) {
            TREE_HEAD::time++;
            if (i % 5000 == 0) {
                cout << "i:" << i << " ";
                TREE_HEAD::clear();
            }
            double base_obj = TREE_HEAD::OBJ_noramlize(0, tss.at(i));
            int min_idx = TREE_HEAD::get_best_idx(tss.at(i));
            double obj = TREE_HEAD::OBJ_noramlize(min_idx, tss.at(i));

            if (obj>object){
                if (i<=sample_count) {
                    int idx = TREE_HEAD::regi_not_fix(tss.at(i), base_seg_cnt);
                    TREE_HEAD::add_count(idx);
                }else{
                    TREE_HEAD::add_count(min_idx);
                }

            }else{//达到预期标准
                TREE_HEAD::add_count(min_idx);
                if (min_idx != 0){
                    //cout << "base obj " << base_obj << "\ti:" << i << " succed:" << obj << " " << min_idx << endl;
                }
            }
        }
        TREE_HEAD::clear_to(256);

        cout<<"the index has a count of :"<<TREE_HEAD::importance.size()<<endl;
        for (int i=0;i<TREE_HEAD::importance.size(); i++){
            if (TREE_HEAD::importance.at(i) >= 5){
                if (flag_oprint_order){
                    cout << "birthday: " << TREE_HEAD::birthday.at(i) << " importance: " << TREE_HEAD::importance.at(i) << endl;
                }
            }
        }

    }

    static void draw_picture(vector<vector<double>>tss,int base_seg_cnt){

        vector<double> base_obj_list;
        vector<double> real_dist_list;
        vector<double> base_dist_list;


        int query_count=min2(tss.size(),200);
        bool flag_set_mean= true;
        bool flag_normlize=false;
        MY_BASIC_FILE pw = MY_BASIC_FILE("./draw_picture_table");
        pw.open_ascii_append();
        pw.write("base_seg_cont= "+ to_string(base_seg_cnt)+"\t"+"flag_set_mean: "+ to_string(flag_set_mean)+"\tflag_set_norm: "+to_string(flag_normlize)+"\n" );

        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();
        auto arrs =ARRA::get_several_segment(TREE_HEAD::ts_length,base_seg_cnt);
        TREE_HEAD::regi(arrs.at(0));


        if (flag_normlize){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            //减去均值
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }


        double sum_original=0; double sum_total_dev=0;

        for (int cnt=0;cnt<tss.size();cnt++){
            double before_obj= TREE_HEAD::OBJ_noramlize(0,tss.at(cnt));
            sum_original+=before_obj;
            double mean,std;
            calculate_mu_std<double>(&(tss[cnt][0]),0,tss.at(cnt).size(),&mean,&std);
            sum_total_dev+= std * std * tss.at(0).size();
        }


        cout << "normalized obj: " << sum_original / sum_total_dev << "\tpredicted tlb: " << sqrt(1 - sum_original / sum_total_dev) << endl;
        pw.write("normalized obj: " + to_string(sum_original / sum_total_dev) + " predicted_tlb_if_norm: " + to_string(sqrt(1 - sum_original / sum_total_dev)) + "\n");


        double total_sum_old=0;
        double total_dist_from_mean=0;
        int factor=tss.size()/query_count;
        for (int cnt=0;cnt<query_count;cnt++){
            auto query=tss.at(cnt*factor);
            double mu_Q= CalcUtil::calculate_mu(&query[0],0,query.size());

            double avg_old=0;
            for (int i=0;i<tss.size();i++){
                double base_dist=TREE_HEAD::new_dist(tss.at(i),query,0,false);
                double real = DistUtil::euclideanDist(query, tss[i]);
                if (real<0.00001){
                    avg_old+=1;
                    continue;

                }
                double old_ratio=base_dist/real;    avg_old+=old_ratio;
                double mu_X= CalcUtil::calculate_mu(&tss.at(i)[0],0,tss.at(i).size());

                total_dist_from_mean+=tss.at(0).size()*(mu_Q-mu_X)*(mu_Q-mu_X);
            }
            total_sum_old+=avg_old;
            if ((total_dist_from_mean<1) && (flag_normlize== false)){
                //return;
            }
        }




        cout<<"\told: "<<total_sum_old/tss.size()/query_count<<endl;
        pw.write("tlb: "+ to_string(total_sum_old/tss.size()/query_count)+ "\tpredicted_tlb_for_unnormalized: "+ to_string(sqrt(1-sum_original/(sum_total_dev+total_dist_from_mean/query_count)))+"\n"+"\n");
        pw.safe_close();
    }


    static void exec2(int base_seg,int seed,vector<vector<double>>tss){

        vector<double> diff_dist;
        vector<double> diff_obj;
        vector<double> diff_dist2;

        vector<double> base_obj_list;
        vector<double> real_dist_list;
        vector<double> base_dist_list;


        int cnt_=min2(tss.size(),200);cnt_=100;
        //cnt_=100;

        int ts_count=10000;int ts_length=256; int base_seg_cnt=16; int sample_count=1; int query_count=200;
        bool flag_set_mean= true; bool flag_print_query_avg= true; bool flag_oprint_order= true;
        MY_BASIC_FILE pw = MY_BASIC_FILE("./tightness_claim");
        pw.open_ascii_append();
        pw.write("base_seg_cont= "+ to_string(base_seg_cnt)+"\t"+"flag_set_mean: "+ to_string(flag_set_mean)+"\n" );

        TREE_HEAD::clear_all();
        if (!tss.empty()) ts_length=tss.at(0).size();

        TREE_HEAD::ts_length=ts_length;
        std::default_random_engine engine; //引擎
        engine.seed(seed);

        auto arrs =ARRA::get_several_segment(TREE_HEAD::ts_length,base_seg_cnt);



        if (tss.empty()){
            tss=vector<vector<double>>();
            std::normal_distribution<double> n(0, 1); //均值, 方差
            for (long long i=0;i<ts_count;i++){
                double current=n(engine);
                vector<double> data=vector<double>();
                for (long long j=0;j<ts_length;j++){
                    double step =n(engine);
                    current+=step;
                    data.emplace_back(current);

                }
                 CZMUTIUL::normalize(data);
                tss.emplace_back(data);
            }

        }

        else{
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            //减去均值
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }


        //TREE_HEAD::regi(arrs.at(0));

        for(auto arr: arrs){
            TREE_HEAD::regi(arr);
        }

        double sum_improved=0;   double sum_original=0; double sum_total=0;

        for (int cnt=0;cnt<cnt_;cnt++){
            double before_obj= TREE_HEAD::OBJ_noramlize(0,tss.at(cnt));
            sum_original+=before_obj;
            double mean,std;
            calculate_mu_std<double>(&(tss[cnt][0]),0,tss.at(cnt).size(),&mean,&std);
            sum_total+=std*std*tss.at(0).size();

        }

        for (int cnt=0;cnt<cnt_;cnt++){
            TREE_HEAD::time++;
            // int num= TREE_HEAD::regi_not_fix(tss.at(cnt),base_seg_cnt);
            int num= TREE_HEAD::regi_not_perm(tss.at(cnt),base_seg_cnt);
            //int num= TREE_HEAD::regi_not_fix(tss.at(cnt),base_seg_cnt);
            TREE_HEAD::add_count(num);
            double obj=TREE_HEAD::OBJ_noramlize(num,tss.at(cnt));
            sum_improved+=obj;
        }

        double  object_obj= (sum_original + sum_improved) / cnt_ / 2;
        cout << "avg_obj_opt:" << sum_improved/cnt_ << "\tavg_origin:\t" <<sum_original/cnt_ << "object_obj: " << object_obj << endl;

        cout<<"normalized obj:"<<sum_original/sum_total<< "predicted tlb:"<<sqrt(1-sum_original/sum_total)<<endl;
        pw.write("normalized obj: "+ to_string(sum_original/sum_total)+" normalized obj: "+ to_string(sqrt(1-sum_original/sum_total))+"\n");

        for (int i=1;i<tss.size();i++){
            TREE_HEAD::time++;
            if (i%5000==0){
                cout<<"i:"<<i <<" ";
                TREE_HEAD::clear();
            }
            double before_obj= TREE_HEAD::OBJ_noramlize(0,tss.at(i));
            double base_obj=TREE_HEAD::OBJ_noramlize(0,tss.at(i));
            int min_idx=TREE_HEAD::get_best_idx(tss.at(i));
            double obj=TREE_HEAD::OBJ_noramlize(min_idx, tss.at(i));

            if (obj > object_obj){
                if (i<=sample_count){
                    int idx=TREE_HEAD::regi_not_perm(tss.at(i),base_seg_cnt);
                    TREE_HEAD::add_count(idx);

                }
                else{
                    TREE_HEAD::add_count(min_idx);
                }
            }else{
                TREE_HEAD::add_count(min_idx);
                if (min_idx != 0){
                }
            }
        }
        TREE_HEAD::clear_to(128);

        int sum=0;
        cout<<"the index has a count of :"<<TREE_HEAD::importance.size()<<endl;
        for (int i=0;i<TREE_HEAD::importance.size(); i++){
            if (TREE_HEAD::importance.at(i) >= 5){
                if (flag_oprint_order){
                    cout << "birthday: " << TREE_HEAD::birthday.at(i) << " importance: " << TREE_HEAD::importance.at(i) << endl;
                }
                sum+=TREE_HEAD::importance.at(i);
            }
        }


        vector<int> center_list=vector<int>();
        for (int i=0;i<tss.size();i++){
            double base_obj=TREE_HEAD::OBJ_noramlize(0,tss.at(i));
            int min_idx=TREE_HEAD::get_best_idx(tss.at(i));
            double new_obj=TREE_HEAD::OBJ_noramlize(min_idx,tss.at(i));
            if (base_obj <= object_obj){
                min_idx=0;
            }
            if (base_obj<=new_obj){
                min_idx=0;
            }
            center_list.emplace_back(min_idx);
        }

        auto arrs2 =ARRA::get_several_segment(TREE_HEAD::ts_length,base_seg_cnt+1);
        int new_idx=  TREE_HEAD::regi(arrs2.at(0));

        double total_sum_old=0;
        double total_sum_old_p1=0;
        double total_sum_std=0;
        double total_sum_new=0;
        double total_cnt=0;
        double used_cnt=0;

        for (int cnt=0;cnt<query_count;cnt++){

            auto query=tss.at(cnt+cnt_);
            double avg_new=0;
            double avg_old=0;
            double avg_old_p1=0;
            double avg_old_std=0;
            double min_ratio=0;

            double query_base_obj=TREE_HEAD::OBJ_noramlize(0,query);
            cout<<"query_obj: "<<query_base_obj<<endl;

            int n=0;
            double min_dist=DOUBLE_MAX_VALUE;
            double min_dist_old=DOUBLE_MAX_VALUE;
            for (int i=0;i<tss.size();i++){

                double query_new_obj=TREE_HEAD::OBJ_noramlize(center_list.at(i),query);

                double base_obj=TREE_HEAD::OBJ_noramlize(0,tss.at(i));
                double base_dist=TREE_HEAD::new_dist(tss.at(i),query,0,false);
                double base_obj_p1=TREE_HEAD::OBJ_noramlize(new_idx,tss.at(i));
                double base_dist_p1=TREE_HEAD::new_dist(tss.at(i),query,new_idx,false);
                double new_dist_std=TREE_HEAD::new_dist(tss.at(i),query,0,true);


                double new_obj=TREE_HEAD::OBJ_noramlize(center_list.at(i),tss.at(i));
                double new_dist=TREE_HEAD::new_dist(tss.at(i),query,center_list.at(i), false);

                double real = DistUtil::euclideanDist(query, tss[i]);

                    vector<double> avgQ;
                    vector<double> stdQ;
                    vector<int> length2;
                    TREE_HEAD::get_mu_std_list_according_to_idx(center_list.at(i), query, avgQ, stdQ, length2);


                    double ex=0;
                    double ex2=0;

                for (auto nu:length2){
                    ex+=nu;
                    ex2+=nu*nu;
                    //     cout<<nu<<" ";
                }

                    double tmp=ex2/length2.size()-pow(ex/length2.size(),2);
                    if (tmp>0){
                        tmp=sqrt(tmp);
                    }
                    else{
                        tmp=0;
                    }
                    tmp=tmp*tmp;

                if (abs(new_dist-base_dist)<0.001)  {
                    //continue;
                }else{
                    used_cnt++;
                }
                {
                    diff_dist.emplace_back(new_dist-base_dist);
                    diff_dist2.emplace_back(new_dist*new_dist-base_dist*base_dist);
                    diff_obj.emplace_back(base_obj-new_obj);



                    base_obj_list.emplace_back(base_obj);    //
                    base_dist_list.emplace_back(base_dist); //通过base_dist计算谁是最近的序列
                    real_dist_list.emplace_back(real);       //

                }


                for (auto nu:length2){
                  //  cout<<nu<<" ";
                }

                if(true){
                    if (real<0.0001) continue;

                    double new_ratio=new_dist/real;     avg_new+=new_ratio;
                    double old_ratio=base_dist/real;    avg_old+=old_ratio;
                    avg_old_p1+=base_dist_p1/real;
                    avg_old_std+=new_dist_std/real;
                    n++;
                    //cout<<i<< " "<<new_ratio-old_ratio << " "<< new_ratio <<" "<<old_ratio <<" "<< new_obj<<" "<< base_obj<<endl;
                    if(new_dist>real*1.0001){  cout<<"new dist bigger than real"<<endl;  }
                    if(base_dist>real){     cout<<"old dist bigger than real"<<endl;    }


                    if (min_dist>new_dist){
                        min_dist=new_dist;
                        used_cnt--;
                       // cout<<i<<endl;
                    }

                    if(min_dist_old>base_dist){
                        min_dist_old=base_dist;
                        min_ratio=min_dist_old/real;
                    }

                    if (base_dist_p1<1){
                        cout<<"debug"<<endl;
                    }
                }




            }
            total_sum_new+=avg_new;
            total_sum_old+=avg_old;
            total_sum_old_p1+=avg_old_p1;
            total_sum_std+=avg_old_std;
            total_cnt+=n;


            analy_series_for_the_nearest_series(base_obj_list, base_dist_list);
            analy_series_for_the_nearest_series( real_dist_list , base_dist_list);

            base_obj_list.clear();
            base_dist_list.clear();
            real_dist_list.clear();



            if (flag_print_query_avg){
                cout<<" \tQuery ID: "<<cnt<< "\told: "<<avg_old/n<<" \tnew: "<<avg_new/n<< "\tdiff: "<< (avg_new-avg_old)/n<< " min_dist "<<min_dist<<" old_min_dist: "<<min_dist_old<<endl;
                cout<<"\t\t \t"<<" p1:"<<avg_old_p1/n<<"\t std:"<<avg_old_std/n<<"\tmin_ratio: "<<min_ratio<<endl;
                if (min_dist<min_dist_old) cout<<"loose"<<endl;
                if (min_dist>min_dist_old) cout<<"win"<<endl;
            }

            if (avg_old>avg_new){
     //           cout<<"fuck"<<endl;
            }
        }

        analy_series(diff_dist2,diff_obj);
        analy_series(diff_dist,diff_obj);

        cout<<" \tcnt: "<<total_cnt<< "\told: "<<total_sum_old/total_cnt<<" \tnew: "<<total_sum_new/total_cnt<<" \tdiff: "<<(total_sum_new-total_sum_old)/total_cnt<<"\tp1: "<<total_sum_old_p1/total_cnt<<" \tstd: "<<total_sum_std/total_cnt<<"\t used cnt:"<<used_cnt<<endl;
        pw.write("old: "+ to_string(total_sum_old/total_cnt)+"\tnew: "+ to_string(total_sum_new/total_cnt) +"\n");
        pw.safe_close();


    }


    static void calculate_tightness_on_data_set(int base_seg,vector<vector<double>>tss){

        cout<<"base seg :"<<base_seg<<endl;
        int cnt_=min2(tss.size(),200);cnt_=0;
        int base_seg_cnt=base_seg; int sample_count=1; int query_count=100;
        bool flag_set_mean= true; bool flag_print_query_avg= false; bool flag_oprint_order= true; bool flag_normalzied= true;
        MY_BASIC_FILE pw = MY_BASIC_FILE("./tightness_claim");
        pw.open_ascii_append();
        pw.write("base_seg_cont= "+ to_string(base_seg_cnt)+"\t"+"flag_set_mean: "+ to_string(flag_set_mean)+"\n" );

        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();

        //数据预处理
        if (flag_normalzied){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }

        //划分计划
        auto arras =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt);
        TREE_HEAD::regi(arras.at(0)); int idx_base_line=0;

        //auto arra=  ARRA::get_arrangement_DP_no_permautation(tss, base_seg_cnt);
        auto arra=arras.at(0);
        TREE_HEAD::regi(arra); int idx_DP=1;


        auto arras2 =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt + 1);
        int idx_p1=  TREE_HEAD::regi(arras2.at(0));


        //新划分计划的摘要
        for (int i=0;i<arra.length.size();i++){
            cout<<arra.length.at(i)<<" ";
        }

        double sum_original_obj=0;//原始的obj值
        for (int i=0;i<tss.size();i++){
            double mu,sigma;
            calculate_mu_std(&tss.at(i)[0],0,tss.at(0).size(),&mu,&sigma);
            sum_original_obj+= tss.at(0).size() * sigma * sigma;
        }


        double _sum_obj_befor=0;
        double _sum_obj_after=0;
        for (int i=0;i<tss.size();i++){
            _sum_obj_befor+=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
            _sum_obj_after+=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
        }

        cout<<"average: "<<_sum_obj_befor/tss.size()<<" -> "<<_sum_obj_after/tss.size()<<endl;
        cout <<"normalized obj: "<<_sum_obj_befor/sum_original_obj<< "predicted tlb: " << sqrt(1- _sum_obj_befor / sum_original_obj) << "-> " << sqrt(1 - _sum_obj_after / sum_original_obj) << endl;

        double total_sum_base=0; double total_sum_std=0;
        double total_sum_p1=0;double total_sum_new=0;
        int base_min_win=0; int new_min_win=0; int std_min_win=0;

        int step=tss.size()/query_count;

        //每个query 的查询和统计信息
        for (int cnt=0;cnt<query_count;cnt++){
            auto query=tss.at(cnt*step);
            double sum_tlb_new=0; //
            double sum_tlb_base=0; //idx_base
            double sum_tlb_p1=0; //idx_p1
            double sum_tlb_std=0; //idx_base + std

            double min_dist_new=DOUBLE_MAX_VALUE;    double min_dist_p1=DOUBLE_MAX_VALUE; double min_dist_std=DOUBLE_MAX_VALUE;    double min_dist_base=DOUBLE_MAX_VALUE;

            for (int i=0;i<tss.size();i++){
                double query_new_obj=TREE_HEAD::OBJ_noramlize(1,query);

                double base_obj=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
                double base_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_base_line,false);
                double base_obj_p1=TREE_HEAD::OBJ_noramlize(idx_p1, tss.at(i));
                double base_dist_p1=TREE_HEAD::new_dist(tss.at(i), query, idx_p1, false);
                double new_obj=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
                double new_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_DP, false);

                double new_dist_std=TREE_HEAD::new_dist(tss.at(i),query,idx_DP,true);
                double real = DistUtil::euclideanDist(query, tss[i]);

                if (real<0.0001) {
                    continue;
                }

                sum_tlb_new+=new_dist/real;
                sum_tlb_base+=base_dist / real;;
                sum_tlb_p1+= base_dist_p1 / real;
                sum_tlb_std+= new_dist_std / real;
                //cout<<i<< " "<<new_ratio-base_ratio << " "<< new_ratio <<" "<<base_ratio <<" "<< new_obj<<" "<< base_obj<<endl;
                //正确性检查
                if(new_dist>real*1.0001){  cout<<"new dist bigger than real"<<endl;  }
                if(base_dist>real){     cout<<"old dist bigger than real"<<endl;    }
                min_dist_new=min2(min_dist_new, new_dist);
                min_dist_base=min2(min_dist_base,base_dist);
                min_dist_p1=min2(min_dist_p1,base_dist_p1);
                min_dist_std=min2(min_dist_std,new_dist_std);
            }

            //
            total_sum_new+=sum_tlb_new; total_sum_base+=sum_tlb_base; total_sum_p1+=sum_tlb_p1; total_sum_std+=sum_tlb_std;

            if (min_dist_std>min_dist_p1){
                std_min_win++;
            } else{
                base_min_win++;
            }
            if (min_dist_new>min_dist_p1) new_min_win++;
            //打印 每个query的信息
            if (flag_print_query_avg){
                double query_base_obj=TREE_HEAD::OBJ_noramlize(0,query);
                cout<<"query_obj: "<<query_base_obj<<endl;
                cout << " \tQuery ID: " << cnt << "\told: " << sum_tlb_base / (tss.size() - 1) << " \tnew: " << sum_tlb_new / (tss.size() - 1) << "\tdiff: " << (sum_tlb_new - sum_tlb_base) / (tss.size() - 1) << " min_dist_new " << min_dist_new << " old_min_dist: " << min_dist_base << endl;
                cout << "\t\t \t" << " p1:" << sum_tlb_p1 / (tss.size() - 1) << "\t std:" << sum_tlb_std / (tss.size() - 1)  << endl;
                if (min_dist_new < min_dist_base) cout << "loose" << endl;
                if (min_dist_new > min_dist_base) cout << "win" << endl;
            }
        }

        //输出数据集中的信息
        int total_cnt=(tss.size()-1)*query_count;
        cout << "\tbase line tlb: " << total_sum_base / total_cnt << " \tnew tlb: " << total_sum_new / total_cnt << " \tdiff: " << (total_sum_new - total_sum_base) / total_cnt << "\tp1: " << total_sum_p1 / total_cnt << " \tstd: " << total_sum_std / total_cnt  << endl;
        cout<<"std-p1:\t "<<(total_sum_std-total_sum_p1)/total_cnt<<"  std win: "<<std_min_win<< " p1_win: "<<base_min_win<<" new_win: "<<new_min_win<<endl<<endl;
        //pw.write("old: " + to_string(total_sum_base / total_cnt) + "\tnew: " + to_string(total_sum_new / total_cnt) + "\n");
        pw.safe_close();


    }



    static void calculate_tightness_on_data_set_withEPAA(int base_seg,vector<vector<double>>tss){

        cout<<"base seg : real seg is only half of base seg!"<<base_seg<<endl;
        int cnt_=min2(tss.size(),200);cnt_=0;
        int base_seg_cnt=base_seg/2; int query_count=100;

        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();

        auto arras =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt);
        TREE_HEAD::regi(arras.at(0)); int idx_base_line=0;

        bool flag_normalzied=true;
        //数据预处理
        if (flag_normalzied){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }


        bool flag_set_mean= true;
        if (flag_set_mean){
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }


        double total_sum_base=0; double total_sum_std=0;
        double total_sum_p1=0;double total_sum_new=0;


        int step=tss.size()/query_count;

        for (int cnt=0;cnt<query_count;cnt++){
            auto query=tss.at(cnt*step);
            double sum_tlb_std=0;


            for (int i=0;i<tss.size();i++){
                double new_dist_std_full=TREE_HEAD::dist_EPAA(tss.at(i),query,0,true);
                double real = DistUtil::euclideanDist(query, tss[i]);
                if (real<0.0001) {  continue;   }
                sum_tlb_std+= new_dist_std_full / real;
                if(new_dist_std_full>real*1.0001){  cout<<"new dist bigger than real"<<endl;  }
            }
            total_sum_std+=sum_tlb_std;
        }
        //输出数据集中的信息
        int total_cnt=(tss.size()-1)*query_count;
        cout << "\tbase line tlb: " << total_sum_base / total_cnt << " \tnew tlb: " << total_sum_new / total_cnt << " \tdiff: " << (total_sum_new - total_sum_base) / total_cnt << "\tp1: " << total_sum_p1 / total_cnt << " \tstd: " << total_sum_std / total_cnt  << endl;
    }



    static void calculate_tightness_on_data_set_withFPAA(int base_seg,vector<vector<double>>tss,int coef_for_std){

        cout<<"base seg : real seg is only half of base seg!"<<base_seg<<endl;
        int cnt_=min2(tss.size(),200);cnt_=0;
        int base_seg_cnt=base_seg; int query_count=100;

        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();

        auto arras =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt);
        int paa_idx=TREE_HEAD::regi(arras.at(0));
        auto arras2 =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt-coef_for_std);
        int fpaa_idx=TREE_HEAD::regi(arras2.at(0));

        bool flag_normalzied=true;
        //数据预处理
        if (flag_normalzied){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }


        bool flag_set_mean= true;
        cout<<"set mean: "<<flag_set_mean<<endl;
        if (flag_set_mean){
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }


        double total_sum_base=0; double total_sum_std=0;

        double total_sum_p1=0;double total_sum_new=0;


        int step=tss.size()/query_count;

        //每个query 的查询和统计信息
        for (int cnt=0;cnt<query_count;cnt++){
            auto query=tss.at(cnt*step);
            double sum_tlb_std=0;


            for (int i=0;i<tss.size();i++){
                double new_dist_fpaa=TREE_HEAD::dist_FPAA(tss.at(i), query, fpaa_idx, coef_for_std);
                double base=TREE_HEAD::new_dist(tss.at(i), query, paa_idx, false);
                double real = DistUtil::euclideanDist(query, tss[i]);
                if (real<0.0001) {  continue;   }
                sum_tlb_std+= new_dist_fpaa / real;
                total_sum_base+= base/real;
                if(new_dist_fpaa > real * 1.0001){  cout << "new dist bigger than real" << endl;  }
            }
            total_sum_std+=sum_tlb_std;
        }
        //输出数据集中的信息
        int total_cnt=(tss.size()-1)*query_count;
        cout << "\tbase line tlb: " << total_sum_base / total_cnt << " \tnew tlb: " << total_sum_new / total_cnt << " \tdiff: " << (total_sum_new - total_sum_base) / total_cnt << "\tp1: " << total_sum_p1 / total_cnt << " \tstd: " << total_sum_std / total_cnt  << endl;
    }



    static void calculate_tightness_on_data_set_with_DP(int base_seg,vector<vector<double>>tss){

        cout<<"base seg :"<<base_seg<<endl;
        int cnt_=min2(tss.size(),200);cnt_=0;
        int base_seg_cnt=base_seg; int sample_count=1; int query_count=100;
        bool flag_set_mean= true; bool flag_print_query_avg= false; bool flag_oprint_order= true; bool flag_normalzied= true;
        MY_BASIC_FILE pw = MY_BASIC_FILE("./tightness_claim");
        pw.open_ascii_append();
        pw.write("base_seg_cont= "+ to_string(base_seg_cnt)+"\t"+"flag_set_mean: "+ to_string(flag_set_mean)+"\n" );

        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();

        //数据预处理
        if (flag_normalzied){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }

        //划分计划
        auto arras =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt);
        TREE_HEAD::regi(arras.at(0)); int idx_base_line=0;

        auto arra=  ARRA::get_arrangement_DP_no_permautation(tss, base_seg_cnt);
        //auto arra=arras.at(0);
        TREE_HEAD::regi(arra); int idx_DP=1;


        auto arras2 =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt + 1);
        int idx_p1=  TREE_HEAD::regi(arras2.at(0));


        //新划分计划的摘要
        for (int i=0;i<arra.length.size();i++){
            cout<<arra.length.at(i)<<" ";
        }

        double sum_original_obj=0;//原始的obj值
        for (int i=0;i<tss.size();i++){
            double mu,sigma;
            calculate_mu_std(&tss.at(i)[0],0,tss.at(0).size(),&mu,&sigma);
            sum_original_obj+= tss.at(0).size() * sigma * sigma;
        }


        double _sum_obj_befor=0;
        double _sum_obj_after=0;
        for (int i=0;i<tss.size();i++){
            _sum_obj_befor+=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
            _sum_obj_after+=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
        }

        cout<<"average: "<<_sum_obj_befor/tss.size()<<" -> "<<_sum_obj_after/tss.size()<<endl;
        cout <<"normalized obj: "<<_sum_obj_befor/sum_original_obj<< "predicted tlb: " << sqrt(1- _sum_obj_befor / sum_original_obj) << "-> " << sqrt(1 - _sum_obj_after / sum_original_obj) << endl;

        double total_sum_base=0; double total_sum_std=0;
        double total_sum_p1=0;double total_sum_new=0;
        int base_min_win=0; int new_min_win=0; int std_min_win=0;

        int step=tss.size()/query_count;

        //每个query 的查询和统计信息
        for (int cnt=0;cnt<query_count;cnt++){
            auto query=tss.at(cnt*step);
            double sum_tlb_new=0; //各种尝试
            double sum_tlb_base=0; //idx_base
            double sum_tlb_p1=0; //idx_p1
            double sum_tlb_std=0; //idx_base + std

            double min_dist_new=DOUBLE_MAX_VALUE;    double min_dist_p1=DOUBLE_MAX_VALUE; double min_dist_std=DOUBLE_MAX_VALUE;    double min_dist_base=DOUBLE_MAX_VALUE;

            for (int i=0;i<tss.size();i++){
                double query_new_obj=TREE_HEAD::OBJ_noramlize(1,query);

                double base_obj=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
                double base_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_base_line,false);
                double base_obj_p1=TREE_HEAD::OBJ_noramlize(idx_p1, tss.at(i));
                double base_dist_p1=TREE_HEAD::new_dist(tss.at(i), query, idx_p1, false);
                double new_obj=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
                double new_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_DP, false);

                double new_dist_std=TREE_HEAD::new_dist(tss.at(i),query,idx_DP,true);
                double real = DistUtil::euclideanDist(query, tss[i]);

                if (real<0.0001) {
                    continue;
                }

                sum_tlb_new+=new_dist/real;
                sum_tlb_base+=base_dist / real;;
                sum_tlb_p1+= base_dist_p1 / real;
                sum_tlb_std+= new_dist_std / real;
                //cout<<i<< " "<<new_ratio-base_ratio << " "<< new_ratio <<" "<<base_ratio <<" "<< new_obj<<" "<< base_obj<<endl;
                //正确性检查
                if(new_dist>real*1.0001){  cout<<"new dist bigger than real"<<endl;  }
                if(base_dist>real){     cout<<"old dist bigger than real"<<endl;    }
                min_dist_new=min2(min_dist_new, new_dist);
                min_dist_base=min2(min_dist_base,base_dist);
                min_dist_p1=min2(min_dist_p1,base_dist_p1);
                min_dist_std=min2(min_dist_std,new_dist_std);
            }

            //
            total_sum_new+=sum_tlb_new; total_sum_base+=sum_tlb_base; total_sum_p1+=sum_tlb_p1; total_sum_std+=sum_tlb_std;

            if (min_dist_std>min_dist_p1){
                std_min_win++;
            }
            if (min_dist_new>min_dist_base) new_min_win++;
            if (min_dist_base>min_dist_p1) base_min_win++;
            if (flag_print_query_avg){
                double query_base_obj=TREE_HEAD::OBJ_noramlize(0,query);
                cout<<"query_obj: "<<query_base_obj<<endl;
                cout << " \tQuery ID: " << cnt << "\told: " << sum_tlb_base / (tss.size() - 1) << " \tnew: " << sum_tlb_new / (tss.size() - 1) << "\tdiff: " << (sum_tlb_new - sum_tlb_base) / (tss.size() - 1) << " min_dist_new " << min_dist_new << " old_min_dist: " << min_dist_base << endl;
                cout << "\t\t \t" << " p1:" << sum_tlb_p1 / (tss.size() - 1) << "\t std:" << sum_tlb_std / (tss.size() - 1)  << endl;
                if (min_dist_new < min_dist_base) cout << "loose" << endl;
                if (min_dist_new > min_dist_base) cout << "win" << endl;
            }
        }

        int total_cnt=(tss.size()-1)*query_count;
        cout << "\tbase line tlb: " << total_sum_base / total_cnt << " \tnew tlb: " << total_sum_new / total_cnt << " \tdiff: " << (total_sum_new - total_sum_base) / total_cnt << "\tp1: " << total_sum_p1 / total_cnt << " \tstd: " << total_sum_std / total_cnt  << endl;
        cout<<"std-p1:\t "<<(total_sum_std-total_sum_p1)/total_cnt<<"  std win: "<<std_min_win<< " base_win: "<<base_min_win<<" new_win: "<<new_min_win<<endl<<endl;
        pw.safe_close();


    }


    static void calculate_tightness_on_data_set_with_DP_timer(int base_seg,vector<vector<double>>tss,My_timer & timer){

        cout<<"base seg :"<<base_seg<<endl;
        int cnt_=min2(tss.size(),200);cnt_=0;
        int base_seg_cnt=base_seg;
        bool flag_set_mean= true; bool flag_print_query_avg= false; bool flag_oprint_order= true; bool flag_normalzied= true;


        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();

        if (flag_normalzied){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }

        timer.resume();
        auto arra=  ARRA::get_arrangement_DP_no_permautation(tss, base_seg_cnt);
        timer.suspend();

    }

    static void calculate_tightness_on_data_set_fast_imp_timer(int base_seg,vector<vector<double>>tss,My_timer & timer){
        cout<<"only used for measure time!!"<<endl;
        int cnt_=min2(tss.size(),200);cnt_=0;
        int base_seg_cnt=base_seg;
        bool flag_set_mean= true; bool flag_print_query_avg= false; bool flag_oprint_order= true; bool flag_normalzied= true;


        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();



        //数据预处理:不计算时间
        if (flag_normalzied){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }

        auto arras =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt);
        auto arra=arras.at(0);

        timer.resume();
        auto lll2=ARRA::l_batch_swap_imp__(tss, arra, base_seg_cnt,30,1.001);
        timer.suspend();
    }






    static void calculate_tightness_on_data_set_fast_imp(int base_seg,vector<vector<double>>tss){

        cout<<"base seg :"<<base_seg<<endl;
        int cnt_=min2(tss.size(),200);cnt_=0;
        int base_seg_cnt=base_seg; int sample_count=1; int query_count=100;
        bool flag_set_mean= true; bool flag_print_query_avg= false; bool flag_oprint_order= true; bool flag_normalzied= true;
        MY_BASIC_FILE pw = MY_BASIC_FILE("./tightness_claim");
        pw.open_ascii_append();
        pw.write("base_seg_cont= "+ to_string(base_seg_cnt)+"\t"+"flag_set_mean: "+ to_string(flag_set_mean)+"\n" );

        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();

        //数据预处理
        if (flag_normalzied){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }

        //划分计划
        auto arras =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt);
        TREE_HEAD::regi(arras.at(0)); int idx_base_line=0;

        auto arra=arras.at(0);
        TREE_HEAD::regi(arra); int idx_DP=1;



        auto arras2 =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt + 1);
        int idx_p1=  TREE_HEAD::regi(arras2.at(0));


        //新划分计划的摘要
        for (int i=0;i<arra.length.size();i++){
            cout<<arra.length.at(i)<<" ";
        }
        cout<<endl;

        double sum_original_obj=0;//原始的obj值
        for (int i=0;i<tss.size();i++){
            double mu,sigma;
            calculate_mu_std(&tss.at(i)[0],0,tss.at(0).size(),&mu,&sigma);
            sum_original_obj+= tss.at(0).size() * sigma * sigma;
        }


        auto lll2=ARRA::l_batch_swap_imp__(tss, arra, base_seg_cnt,30,1.001);
        F::check(lll2);
        int idx_imp=TREE_HEAD::regi(lll2);




        double _sum_obj_befor=0;
        double _sum_obj_after=0;
        double _sum_obj_new=0;
        for (int i=0;i<tss.size();i++){
            _sum_obj_befor+=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
            _sum_obj_after+=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
            _sum_obj_new+=TREE_HEAD::OBJ_noramlize(idx_imp, tss.at(i));
        }

        cout<<"average: "<<_sum_obj_befor/tss.size()<<" -> "<<_sum_obj_after/tss.size()<<"  ->  "<<_sum_obj_new/tss.size()<<endl;
        cout <<"normalized obj: "<<_sum_obj_befor/sum_original_obj<< "predicted tlb: " << sqrt(1- _sum_obj_befor / sum_original_obj) << "-> " << sqrt(1 - _sum_obj_after / sum_original_obj) << "-> " << sqrt(1 - _sum_obj_new / sum_original_obj) << endl;


        double total_sum_base=0; double total_sum_std=0;
        double total_sum_p1=0;double total_sum_new=0; double total_sum_imp=0;
        int base_min_win=0; int new_min_win=0; int std_min_win=0;

        int step=tss.size()/query_count;

        //每个query 的查询和统计信息
        for (int cnt=0;cnt<query_count;cnt++){
            auto query=tss.at(cnt*step);
            double sum_tlb_new=0; //各种尝试
            double sum_tlb_base=0; //idx_base
            double sum_tlb_p1=0; //idx_p1
            double sum_tlb_std=0; //idx_base + std
            double sum_tlb_imp=0;

            double min_dist_new=DOUBLE_MAX_VALUE;    double min_dist_p1=DOUBLE_MAX_VALUE; double min_dist_std=DOUBLE_MAX_VALUE;    double min_dist_base=DOUBLE_MAX_VALUE;

            for (int i=0;i<tss.size();i++){
                double query_new_obj=TREE_HEAD::OBJ_noramlize(1,query);

                double base_obj=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
                double base_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_base_line,false);
                double base_obj_p1=TREE_HEAD::OBJ_noramlize(idx_p1, tss.at(i));
                double base_dist_p1=TREE_HEAD::new_dist(tss.at(i), query, idx_p1, false);
                double new_obj=TREE_HEAD::OBJ_noramlize(idx_imp,tss.at(i));
                double new_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_imp, false);

                double new_imp=TREE_HEAD::new_dist(tss.at(i), query, idx_imp, false);

                double new_dist_std=TREE_HEAD::new_dist(tss.at(i),query,idx_imp,true);
                double real = DistUtil::euclideanDist(query, tss[i]);

                if (real<0.0001) {
                    continue;
                }
                if (new_imp>real){
                    cout<<"wrong new lb"<<endl;
                    exit(4);
                }

                sum_tlb_new+=new_dist/real;
                sum_tlb_base+=base_dist / real;;
                sum_tlb_p1+= base_dist_p1 / real;
                sum_tlb_std+= new_dist_std / real;
                sum_tlb_imp+=new_imp/real;

                if(new_dist>real*1.0001){  cout<<"new dist bigger than real"<<endl;  }
                if(base_dist>real){     cout<<"old dist bigger than real"<<endl;    }
                min_dist_new=min2(min_dist_new, new_dist);
                min_dist_base=min2(min_dist_base,base_dist);
                min_dist_p1=min2(min_dist_p1,base_dist_p1);
                min_dist_std=min2(min_dist_std,new_dist_std);
            }

            //
            total_sum_new+=sum_tlb_new; total_sum_base+=sum_tlb_base; total_sum_p1+=sum_tlb_p1; total_sum_std+=sum_tlb_std; total_sum_imp+=sum_tlb_imp;

            if (min_dist_std>min_dist_p1){
                std_min_win++;
            }
            if (min_dist_new>min_dist_base) new_min_win++;
            if (min_dist_base>min_dist_p1) base_min_win++;
            //打印 每个query的信息
            if (flag_print_query_avg){
                double query_base_obj=TREE_HEAD::OBJ_noramlize(0,query);
                cout<<"query_obj: "<<query_base_obj<<endl;
                cout << " \tQuery ID: " << cnt << "\told: " << sum_tlb_base / (tss.size() - 1) << " \tnew: " << sum_tlb_new / (tss.size() - 1) << "\tdiff: " << (sum_tlb_new - sum_tlb_base) / (tss.size() - 1) << " min_dist_new " << min_dist_new << " old_min_dist: " << min_dist_base << endl;
                cout << "\t\t \t" << " p1:" << sum_tlb_p1 / (tss.size() - 1) << "\t std:" << sum_tlb_std / (tss.size() - 1)  << endl;
                if (min_dist_new < min_dist_base) cout << "loose" << endl;
                if (min_dist_new > min_dist_base) cout << "win" << endl;
            }
        }

        //输出数据集中的信息
        int total_cnt=(tss.size()-1)*query_count;
        cout << "\tbase line tlb: " << total_sum_base / total_cnt << " \tnew tlb: " << total_sum_new / total_cnt << " \tdiff: " << (total_sum_new - total_sum_base) / total_cnt << "\tp1: " << total_sum_p1 / total_cnt << " \tstd: " << total_sum_std / total_cnt  << endl;
        cout<<"imp tlb:  "<<total_sum_imp/total_cnt<<endl;
        cout<<"std-p1:\t "<<(total_sum_std-total_sum_p1)/total_cnt<<"  std win: "<<std_min_win<< " base_win: "<<base_min_win<<" new_win: "<<new_min_win<<endl<<endl;
        pw.safe_close();


    }




    static void calculate_tightness_on_data_set_with_DP_imp(int base_seg,vector<vector<double>>tss){

        cout<<"base seg :"<<base_seg<<endl;
        int cnt_=min2(tss.size(),200);cnt_=0;
        int base_seg_cnt=base_seg; int sample_count=1; int query_count=100;
        bool flag_set_mean= true; bool flag_print_query_avg= false; bool flag_oprint_order= true; bool flag_normalzied= true;
        MY_BASIC_FILE pw = MY_BASIC_FILE("./tightness_claim");
        pw.open_ascii_append();
        pw.write("base_seg_cont= "+ to_string(base_seg_cnt)+"\t"+"flag_set_mean: "+ to_string(flag_set_mean)+"\n" );

        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();

        //数据预处理
        if (flag_normalzied){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }

        //划分计划
        auto arras =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt);
        TREE_HEAD::regi(arras.at(0)); int idx_base_line=0;

        auto arra=  ARRA::get_arrangement_DP_no_permautation(tss, base_seg_cnt);
        //auto arra=arras.at(0);
        TREE_HEAD::regi(arra); int idx_DP=1;



        auto arras2 =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt + 1);
        int idx_p1=  TREE_HEAD::regi(arras2.at(0));


        //新划分计划的摘要
        for (int i=0;i<arra.length.size();i++){
            cout<<arra.length.at(i)<<" ";
        }
        cout<<endl;

        double sum_original_obj=0;//原始的obj值
        for (int i=0;i<tss.size();i++){
            double mu,sigma;
            calculate_mu_std(&tss.at(i)[0],0,tss.at(0).size(),&mu,&sigma);
            sum_original_obj+= tss.at(0).size() * sigma * sigma;
        }

        //auto lll= ARRA::one_batch_swap_imp(tss, arra, base_seg_cnt);

        auto lll3=ARRA::l_batch_swap_imp__(tss, arra, base_seg_cnt,100);
        F::check(lll3);

        int idx_imp=TREE_HEAD::regi(lll3);





        double _sum_obj_befor=0;
        double _sum_obj_after=0;
        double _sum_obj_new=0;
        for (int i=0;i<tss.size();i++){
            _sum_obj_befor+=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
            _sum_obj_after+=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
            _sum_obj_new+=TREE_HEAD::OBJ_noramlize(idx_imp, tss.at(i));
        }

        cout<<"average: "<<_sum_obj_befor/tss.size()<<" -> "<<_sum_obj_after/tss.size()<<"  ->  "<<_sum_obj_new/tss.size()<<endl;
        cout <<"normalized obj: "<<_sum_obj_befor/sum_original_obj<< "predicted tlb: " << sqrt(1- _sum_obj_befor / sum_original_obj) << "-> " << sqrt(1 - _sum_obj_after / sum_original_obj) << "-> " << sqrt(1 - _sum_obj_new / sum_original_obj) << endl;

        //cout<<"DEBUG: sum obj difference"<<(_sum_obj_new-_sum_obj_after)<<endl;

        double total_sum_base=0; double total_sum_std=0;
        double total_sum_p1=0;double total_sum_new=0; double total_sum_imp=0;
        int base_min_win=0; int new_min_win=0; int std_min_win=0;

        int step=tss.size()/query_count;

        //每个query 的查询和统计信息
        for (int cnt=0;cnt<query_count;cnt++){
            auto query=tss.at(cnt*step);
            double sum_tlb_new=0; //各种尝试
            double sum_tlb_base=0; //idx_base
            double sum_tlb_p1=0; //idx_p1
            double sum_tlb_std=0; //idx_base + std
            double sum_tlb_imp=0;

            double min_dist_new=DOUBLE_MAX_VALUE;    double min_dist_p1=DOUBLE_MAX_VALUE; double min_dist_std=DOUBLE_MAX_VALUE;    double min_dist_base=DOUBLE_MAX_VALUE;

            for (int i=0;i<tss.size();i++){
                double query_new_obj=TREE_HEAD::OBJ_noramlize(1,query);

                double base_obj=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
                double base_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_base_line,false);
                double base_obj_p1=TREE_HEAD::OBJ_noramlize(idx_p1, tss.at(i));
                double base_dist_p1=TREE_HEAD::new_dist(tss.at(i), query, idx_p1, false);
                double new_obj=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
                double new_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_DP, false);

                double new_imp=TREE_HEAD::new_dist(tss.at(i), query, idx_imp, false);

                double new_dist_std=TREE_HEAD::new_dist(tss.at(i),query,idx_DP,true);
                double real = DistUtil::euclideanDist(query, tss[i]);

                if (real<0.0001) {
                    continue;
                }

                sum_tlb_new+=new_dist/real;
                sum_tlb_base+=base_dist / real;;
                sum_tlb_p1+= base_dist_p1 / real;
                sum_tlb_std+= new_dist_std / real;
                sum_tlb_imp+=new_imp/real;
                //cout<<i<< " "<<new_ratio-base_ratio << " "<< new_ratio <<" "<<base_ratio <<" "<< new_obj<<" "<< base_obj<<endl;
                //正确性检查
                if(new_dist>real*1.0001){  cout<<"new dist bigger than real"<<endl;  }
                if(base_dist>real){     cout<<"old dist bigger than real"<<endl;    }
                min_dist_new=min2(min_dist_new, new_dist);
                min_dist_base=min2(min_dist_base,base_dist);
                min_dist_p1=min2(min_dist_p1,base_dist_p1);
                min_dist_std=min2(min_dist_std,new_dist_std);
            }

            //
            total_sum_new+=sum_tlb_new; total_sum_base+=sum_tlb_base; total_sum_p1+=sum_tlb_p1; total_sum_std+=sum_tlb_std; total_sum_imp+=sum_tlb_imp;

            if (min_dist_std>min_dist_p1){
                std_min_win++;
            }
            if (min_dist_new>min_dist_base) new_min_win++;
            if (min_dist_base>min_dist_p1) base_min_win++;
            //打印 每个query的信息
            if (flag_print_query_avg){
                double query_base_obj=TREE_HEAD::OBJ_noramlize(0,query);
                cout<<"query_obj: "<<query_base_obj<<endl;
                cout << " \tQuery ID: " << cnt << "\told: " << sum_tlb_base / (tss.size() - 1) << " \tnew: " << sum_tlb_new / (tss.size() - 1) << "\tdiff: " << (sum_tlb_new - sum_tlb_base) / (tss.size() - 1) << " min_dist_new " << min_dist_new << " old_min_dist: " << min_dist_base << endl;
                cout << "\t\t \t" << " p1:" << sum_tlb_p1 / (tss.size() - 1) << "\t std:" << sum_tlb_std / (tss.size() - 1)  << endl;
                if (min_dist_new < min_dist_base) cout << "loose" << endl;
                if (min_dist_new > min_dist_base) cout << "win" << endl;
            }
        }

        //输出数据集中的信息
        int total_cnt=(tss.size()-1)*query_count;
        cout << "\tbase line tlb: " << total_sum_base / total_cnt << " \tnew tlb: " << total_sum_new / total_cnt << " \tdiff: " << (total_sum_new - total_sum_base) / total_cnt << "\tp1: " << total_sum_p1 / total_cnt << " \tstd: " << total_sum_std / total_cnt  << endl;
        cout<<"imp tlb:  "<<total_sum_imp/total_cnt<<endl;
        cout<<"std-p1:\t "<<(total_sum_std-total_sum_p1)/total_cnt<<"  std win: "<<std_min_win<< " base_win: "<<base_min_win<<" new_win: "<<new_min_win<<endl<<endl;
        pw.safe_close();


    }




    static void calculate_tightness_on_data_set_with_combined_stragy(int base_seg,vector<vector<double>>tss){

        cout<<"base seg :"<<base_seg<<endl;
        int cnt_=min2(tss.size(),200);cnt_=0;
        int base_seg_cnt=base_seg; int sample_count=1; int query_count=100;
        bool flag_set_mean= true; bool flag_print_query_avg= false; bool flag_oprint_order= true; bool flag_normalzied= true;
        MY_BASIC_FILE pw = MY_BASIC_FILE("./tightness_claim");
        pw.open_ascii_append();
        pw.write("base_seg_cont= "+ to_string(base_seg_cnt)+"\t"+"flag_set_mean: "+ to_string(flag_set_mean)+"\n" );

        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();

        //数据预处理
        if (flag_normalzied){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }

        //划分计划
        auto arras =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt);
        TREE_HEAD::regi(arras.at(0)); int idx_base_line=0;

        //auto arra=  ARRA::get_arrangement_DP_no_permautation(tss, base_seg_cnt);
        auto arra=arras.at(0);
        TREE_HEAD::regi(arra); int idx_DP=1;


        auto arras2 =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt + 1);
        int idx_p1=  TREE_HEAD::regi(arras2.at(0));


        //新划分计划的摘要
        for (int i=0;i<arra.length.size();i++){
            cout<<arra.length.at(i)<<" ";
        }

        double sum_original_obj=0;//原始的obj值
        for (int i=0;i<tss.size();i++){
            double mu,sigma;
            calculate_mu_std(&tss.at(i)[0],0,tss.at(0).size(),&mu,&sigma);
            sum_original_obj+= tss.at(0).size() * sigma * sigma;
        }


        double _sum_obj_befor=0;
        double _sum_obj_after=0;
        for (int i=0;i<tss.size();i++){
            _sum_obj_befor+=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
            _sum_obj_after+=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
        }

        cout<<"average: "<<_sum_obj_befor/tss.size()<<" -> "<<_sum_obj_after/tss.size()<<endl;
        cout <<"normalized obj: "<<_sum_obj_befor/sum_original_obj<< "predicted tlb: " << sqrt(1- _sum_obj_befor / sum_original_obj) << "-> " << sqrt(1 - _sum_obj_after / sum_original_obj) << endl;

        double total_sum_base=0; double total_sum_std=0;
        double total_sum_p1=0;double total_sum_new=0;
        int base_min_win=0; int new_min_win=0; int std_min_win=0; int std_min_lose=0;
        int use_std_time=0; int TP=0; int FP=0; int TN=0; int FN=0;

        int step=tss.size()/query_count;

        //每个query 的查询和统计信息
        for (int cnt=0;cnt<query_count;cnt++){
            auto query=tss.at(cnt*step);
            double sum_tlb_new=0; //各种尝试
            double sum_tlb_base=0; //idx_base
            double sum_tlb_p1=0; //idx_p1
            double sum_tlb_std=0; //idx_base + std

            double min_dist_new=DOUBLE_MAX_VALUE;    double min_dist_p1=DOUBLE_MAX_VALUE; double min_dist_std=DOUBLE_MAX_VALUE;    double min_dist_base=DOUBLE_MAX_VALUE;

            for (int i=0;i<tss.size();i++){
                double query_new_obj=TREE_HEAD::OBJ_noramlize(idx_DP,query);

                double base_obj=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
                double base_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_base_line,false);
                double base_obj_p1=TREE_HEAD::OBJ_noramlize(idx_p1, tss.at(i));
                double base_dist_p1=TREE_HEAD::new_dist(tss.at(i), query, idx_p1, false);
                double new_obj=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
                double new_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_DP, false);

                double new_dist_std=TREE_HEAD::new_dist(tss.at(i),query,idx_DP,true);
                double real = DistUtil::euclideanDist(query, tss[i]);

                if (real<0.0001) {
                    continue;
                }

                if(base_obj_p1>base_obj){
                    new_dist_std=new_dist_std;
                    use_std_time++;
                    if (new_dist_std>base_dist_p1){
                        TP++;
                    }
                    else{
                        FP++;
                    }

                }
                else{

                    if (new_dist_std>base_dist_p1){
                        FN++;
                    }
                    else{
                        TN++;
                    }
                    new_dist_std=base_dist_p1;

                }


                sum_tlb_new+=new_dist/real;
                sum_tlb_base+=base_dist / real;;
                sum_tlb_p1+= base_dist_p1 / real;
                sum_tlb_std+= new_dist_std / real;
                //正确性检查
                if(new_dist>real*1.0001){  cout<<"new dist bigger than real"<<endl;  }
                if(base_dist>real){     cout<<"old dist bigger than real"<<endl;    }
                min_dist_new=min2(min_dist_new, new_dist);
                min_dist_base=min2(min_dist_base,base_dist);
                min_dist_p1=min2(min_dist_p1,base_dist_p1);
                min_dist_std=min2(min_dist_std,new_dist_std);
            }

            //
            total_sum_new+=sum_tlb_new; total_sum_base+=sum_tlb_base; total_sum_p1+=sum_tlb_p1; total_sum_std+=sum_tlb_std;

            if (min_dist_std>min_dist_p1){
                std_min_win++;
            }
            if (min_dist_std<min_dist_p1) std_min_lose++;
            if (min_dist_new>min_dist_base) new_min_win++;
            if (min_dist_base>min_dist_p1) base_min_win++;
            //打印 每个query的信息
            if (flag_print_query_avg){
                double query_base_obj=TREE_HEAD::OBJ_noramlize(0,query);
                cout<<"query_obj: "<<query_base_obj<<endl;
                cout << " \tQuery ID: " << cnt << "\told: " << sum_tlb_base / (tss.size() - 1) << " \tnew: " << sum_tlb_new / (tss.size() - 1) << "\tdiff: " << (sum_tlb_new - sum_tlb_base) / (tss.size() - 1) << " min_dist_new " << min_dist_new << " old_min_dist: " << min_dist_base << endl;
                cout << "\t\t \t" << " p1:" << sum_tlb_p1 / (tss.size() - 1) << "\t std:" << sum_tlb_std / (tss.size() - 1)  << endl;
                if (min_dist_new < min_dist_base) cout << "loose" << endl;
                if (min_dist_new > min_dist_base) cout << "win" << endl;
            }
        }

        //输出数据集中的信息
        int total_cnt=(tss.size()-1)*query_count;
        cout << "base line tlb: " << total_sum_base / total_cnt << " \tnew tlb: " << total_sum_new / total_cnt << " \tdiff: " << (total_sum_new - total_sum_base) / total_cnt << "\tp1: " << total_sum_p1 / total_cnt << " \tstd: " << total_sum_std / total_cnt  << endl;
        cout<<"std percent: "<<use_std_time*1.0/total_cnt*100<<"%"<<endl;
        cout<<"TPR: "<<TP*1.0/use_std_time<< " FPR: "<<FP*1.0/use_std_time<< " TNR: "<<TN*1.0/(total_cnt-use_std_time)<<" FNR: "<<FN*1.0/(total_cnt-use_std_time) <<endl;

        cout<<"std-p1:\t "<<(total_sum_std-total_sum_p1)/total_cnt<<"  std win: "<<std_min_win<<" std lose: "<<std_min_lose<< " base_win: "<<base_min_win<<" new_win: "<<new_min_win<<endl<<endl;
        pw.safe_close();


    }

    static void calculate_tightness_on_data_set_with_combined_stragy_test(int base_seg,vector<vector<double>>tss){

        cout<<"base seg :"<<base_seg<<endl;
        int cnt_=min2(tss.size(),200);cnt_=0;
        int base_seg_cnt=base_seg; int sample_count=1; int query_count=100;
        bool flag_set_mean= true; bool flag_print_query_avg= false; bool flag_oprint_order= true; bool flag_normalzied= true;
        MY_BASIC_FILE pw = MY_BASIC_FILE("./tightness_claim");
        pw.open_ascii_append();
        pw.write("base_seg_cont= "+ to_string(base_seg_cnt)+"\t"+"flag_set_mean: "+ to_string(flag_set_mean)+"\n" );

        TREE_HEAD::clear_all();
        TREE_HEAD::ts_length=tss.at(0).size();

        //数据预处理
        if (flag_normalzied){
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }

        //划分计划
        auto arras =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt);
        TREE_HEAD::regi(arras.at(0)); int idx_base_line=0;

        auto arra=arras.at(0);
        TREE_HEAD::regi(arra); int idx_DP=1;


        auto arras2 =ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg_cnt + 1);
        int idx_p1=  TREE_HEAD::regi(arras2.at(0));


        //新划分计划的摘要
        for (int i=0;i<arra.length.size();i++){
            cout<<arra.length.at(i)<<" ";
        }

        double sum_original_obj=0;//原始的obj值
        for (int i=0;i<tss.size();i++){
            double mu,sigma;
            calculate_mu_std(&tss.at(i)[0],0,tss.at(0).size(),&mu,&sigma);
            sum_original_obj+= tss.at(0).size() * sigma * sigma;
        }


        double _sum_obj_befor=0;
        double _sum_obj_after=0;
        for (int i=0;i<tss.size();i++){
            _sum_obj_befor+=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
            _sum_obj_after+=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
        }

        cout<<"average: "<<_sum_obj_befor/tss.size()<<" -> "<<_sum_obj_after/tss.size()<<endl;
        cout <<"normalized obj: "<<_sum_obj_befor/sum_original_obj<< "predicted tlb: " << sqrt(1- _sum_obj_befor / sum_original_obj) << "-> " << sqrt(1 - _sum_obj_after / sum_original_obj) << endl;

        double total_sum_base=0; double total_sum_std=0;
        double total_sum_p1=0;double total_sum_new=0;
        int base_min_win=0; int new_min_win=0; int std_min_win=0; int std_min_lose=0;
        int use_std_time=0; int TP=0; int FP=0; int TN=0; int FN=0;
        int general_time=0;

        int step=tss.size()/query_count;


        vector<double> sum_of_dist=vector<double>();
        for (int i=0;i<tss.size();i++){
            for(int j=0;j<tss.size();j++){
                sum_of_dist.emplace_back(DistUtil::euclideanDist(tss[i], tss[j]));
            }
        }

        sort(sum_of_dist.begin(),sum_of_dist.end());
        double quantile=sum_of_dist.at(sum_of_dist.size()/10);




        //每个query 的查询和统计信息
        for (int cnt=0;cnt<query_count;cnt++){
            auto query=tss.at(cnt*step);
            double sum_tlb_new=0; //各种尝试
            double sum_tlb_base=0; //idx_base
            double sum_tlb_p1=0; //idx_p1
            double sum_tlb_std=0; //idx_base + std

            double min_dist_new=DOUBLE_MAX_VALUE;    double min_dist_p1=DOUBLE_MAX_VALUE; double min_dist_std=DOUBLE_MAX_VALUE;    double min_dist_base=DOUBLE_MAX_VALUE;

            for (int i=0;i<tss.size();i++){
                double query_new_obj=TREE_HEAD::OBJ_noramlize(idx_DP,query);

                double base_obj=TREE_HEAD::OBJ_noramlize(idx_base_line,tss.at(i));
                double base_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_base_line,false);
                double base_obj_p1=TREE_HEAD::OBJ_noramlize(idx_p1, tss.at(i));
                double base_dist_p1=TREE_HEAD::new_dist(tss.at(i), query, idx_p1, false);
                double new_obj=TREE_HEAD::OBJ_noramlize(idx_DP,tss.at(i));
                double new_dist=TREE_HEAD::new_dist(tss.at(i),query,idx_DP, false);

                double new_dist_std=TREE_HEAD::new_dist(tss.at(i),query,idx_DP,true);
                double real = DistUtil::euclideanDist(query, tss[i]);

                if (real<0.0001) {
                    continue;
                }
                if (real<quantile){
                    continue;
                }
                general_time++;

                if(base_obj_p1>base_obj){
                    new_dist_std=new_dist_std;
                    use_std_time++;
                    if (new_dist_std>base_dist_p1){
                        TP++;
                    }
                    else{
                        FP++;
                    }

                }
                else{
                    continue;
                    if (new_dist_std>base_dist_p1){
                        FN++;
                    }
                    else{
                        TN++;
                    }
                    new_dist_std=base_dist_p1;

                }


                sum_tlb_new+=new_dist/real;
                sum_tlb_base+=base_dist / real;;
                sum_tlb_p1+= base_dist_p1 / real;
                sum_tlb_std+= new_dist_std / real;
                //cout<<i<< " "<<new_ratio-base_ratio << " "<< new_ratio <<" "<<base_ratio <<" "<< new_obj<<" "<< base_obj<<endl;
                //正确性检查
                if(new_dist>real*1.0001){  cout<<"new dist bigger than real"<<endl;  }
                if(base_dist>real){     cout<<"old dist bigger than real"<<endl;    }
                min_dist_new=min2(min_dist_new, new_dist);
                min_dist_base=min2(min_dist_base,base_dist);
                min_dist_p1=min2(min_dist_p1,base_dist_p1);
                min_dist_std=min2(min_dist_std,new_dist_std);
            }

            //
            total_sum_new+=sum_tlb_new; total_sum_base+=sum_tlb_base; total_sum_p1+=sum_tlb_p1; total_sum_std+=sum_tlb_std;

            if (min_dist_std>min_dist_p1){
                std_min_win++;
            }
            if (min_dist_std<min_dist_p1) std_min_lose++;
            if (min_dist_new>min_dist_base) new_min_win++;
            if (min_dist_base>min_dist_p1) base_min_win++;
            //打印 每个query的信息
            if (flag_print_query_avg){
                double query_base_obj=TREE_HEAD::OBJ_noramlize(0,query);
                cout<<"query_obj: "<<query_base_obj<<endl;
                cout << " \tQuery ID: " << cnt << "\tbase: " << sum_tlb_base / (tss.size() - 1) << " \tnew: " << sum_tlb_new / (tss.size() - 1) << "\tdiff: " << (sum_tlb_new - sum_tlb_base) / (tss.size() - 1) << " min_dist_new " << min_dist_new << " old_min_dist: " << min_dist_base << endl;
                cout << "\t\t \t" << " p1:" << sum_tlb_p1 / (tss.size() - 1) << "\t std:" << sum_tlb_std / (tss.size() - 1)  << endl;
                if (min_dist_new < min_dist_base) cout << "loose" << endl;
                if (min_dist_new > min_dist_base) cout << "win" << endl;
            }
        }

        //输出数据集中的信息
        int total_cnt=(tss.size()-1)*query_count;
        cout << "base line tlb: " << total_sum_base / total_cnt << " \tnew tlb: " << total_sum_new / total_cnt << " \tdiff: " << (total_sum_new - total_sum_base) / total_cnt << "\tp1: " << total_sum_p1 / total_cnt << " \tstd: " << total_sum_std / total_cnt  << endl;
        cout<<"std percent: "<<use_std_time*1.0/total_cnt*100<<"%"<<endl;
        cout<<"not nearest percent: "<<general_time*1.0/total_cnt*100<<"%"<<endl;
        cout<<"TPR: "<<TP*1.0/use_std_time<< " FPR: "<<FP*1.0/use_std_time<< " TNR: "<<TN*1.0/(total_cnt-use_std_time)<<" FNR: "<<FN*1.0/(total_cnt-use_std_time) <<endl;


        cout<<"std-p1:\t "<<(total_sum_std-total_sum_p1)/total_cnt<<"  std win: "<<std_min_win<<" std lose: "<<std_min_lose<< " base_win: "<<base_min_win<<" new_win: "<<new_min_win<<endl<<endl;
        //pw.write("old: " + to_string(total_sum_base / total_cnt) + "\tnew: " + to_string(total_sum_new / total_cnt) + "\n");
        pw.safe_close();


    }




    static void exec3(int base_seg,int seed,vector<vector<double>>tss){

        vector<double> diff_dist;
        vector<double> diff_obj;
        vector<double> diff_dist2;

        vector<double> base_obj_list;
        vector<double> real_dist_list;
        vector<double> base_dist_list;


        int cnt_=min2(tss.size(),200);cnt_=0;
        int ts_count=1000;int ts_length=256; int base_seg_cnt=16; int sample_count=1; int query_count=100;
        bool flag_set_mean= true; bool flag_print_query_avg= false; bool flag_oprint_order= true;
        MY_BASIC_FILE pw = MY_BASIC_FILE("./tightness_claim");
        pw.open_ascii_append();
        pw.write("base_seg_cont= "+ to_string(base_seg_cnt)+"\t"+"flag_set_mean: "+ to_string(flag_set_mean)+"\n" );

        TREE_HEAD::clear_all();
        if (!tss.empty()) ts_length=tss.at(0).size();

        TREE_HEAD::ts_length=ts_length;
        std::default_random_engine engine; //引擎
        engine.seed(seed);

        auto arrs =ARRA::get_several_segment(TREE_HEAD::ts_length,base_seg_cnt);


        if (tss.empty()){
            tss=vector<vector<double>>();
            std::normal_distribution<double> n(0, 1); //均值, 方差
            for (long long i=0;i<ts_count;i++){
                double current=n(engine);
                vector<double> data=vector<double>();
                for (long long j=0;j<ts_length;j++){
                    double step =n(engine);
                    current+=step;
                    data.emplace_back(current);
                }
                CZMUTIUL::normalize(data);
                tss.emplace_back(data);
            }
        }

        else{
            for (int i=0;i<tss.size();i++){
                CZMUTIUL::normalize(tss.at(i));
            }
        }

        if (flag_set_mean){
            //减去均值
            vector<double> average= PERMU::base_data(tss);
            for (int i=0;i<tss.size();i++){
                tss.at(i)=PERMU::minus__(tss.at(i),average);
            }
        }


        TREE_HEAD::regi(arrs.at(0));


        double sum_improved=0;   double sum_original=0; double sum_total=0;

        auto arra=  ARRA::get_arrangement_DP_no_permautation(tss, base_seg_cnt);

        auto lll= ARRA::l_batch_swap_imp__(tss, arra, base_seg_cnt,10,1.0001);

        TREE_HEAD::regi(lll);


        double sum_tss=0;
        for (int i=0;i<tss.size();i++){
            double mu,sigma;
            calculate_mu_std(&tss.at(i)[0],0,tss.at(0).size(),&mu,&sigma);
            sum_tss+=tss.at(0).size()*sigma*sigma;
        }


        for (int i=0;i<arra.length.size();i++){
            cout<<arra.length.at(i)<<" ";
        }
        double _sum_obj_befor=0;
        double _sum_obj_after=0;

        for (int i=0;i<tss.size();i++){
            _sum_obj_befor+=TREE_HEAD::OBJ_noramlize(0,tss.at(i));
            _sum_obj_after+=TREE_HEAD::OBJ_noramlize(1,tss.at(i));
        }
        cout<<"average: "<<_sum_obj_befor/tss.size()<<" -> "<<_sum_obj_after/tss.size()<<endl;
        cout<<"predicted value: " << sqrt(1-_sum_obj_befor/sum_tss) <<"-> "<< sqrt(1-_sum_obj_after/sum_tss)<<endl;



        for (int cnt=0;cnt<cnt_;cnt++){
            double before_obj= TREE_HEAD::OBJ_noramlize(0,tss.at(cnt));
            sum_original+=before_obj;
            double mean,std;
            calculate_mu_std<double>(&(tss[cnt][0]),0,tss.at(cnt).size(),&mean,&std);
            sum_total+=std*std*tss.at(0).size();

        }



        for (int cnt=0;cnt<cnt_;cnt++){
            TREE_HEAD::time++;
            int num= TREE_HEAD::regi_not_perm(tss.at(cnt),base_seg_cnt);
            TREE_HEAD::add_count(num);
            double obj=TREE_HEAD::OBJ_noramlize(num,tss.at(cnt));
            sum_improved+=obj;
        }

        double  object_obj= (sum_original + sum_improved) / cnt_ / 2;
        cout << "avg_obj_opt:" << sum_improved/cnt_ << "\tavg_origin:\t" <<sum_original/cnt_ << "object_obj: " << object_obj << endl;

        cout<<"normalized obj:"<<sum_original/sum_total<< "predicted tlb:"<<sqrt(1-sum_original/sum_total)<<endl;
        pw.write("normalized obj: "+ to_string(sum_original/sum_total)+" normalized obj: "+ to_string(sqrt(1-sum_original/sum_total))+"\n");

        TREE_HEAD::clear_to(128);

        int sum=0;
        cout<<"the index has a count of :"<<TREE_HEAD::importance.size()<<endl;
        for (int i=0;i<TREE_HEAD::importance.size(); i++){
            if (TREE_HEAD::importance.at(i) >= 0){
                if (flag_oprint_order){
                    cout << "birthday: " << TREE_HEAD::birthday.at(i) << " importance: " << TREE_HEAD::importance.at(i) << endl;
                }
                sum+=TREE_HEAD::importance.at(i);
            }
        }


        auto arrs2 =ARRA::get_several_segment(TREE_HEAD::ts_length,base_seg_cnt+1);
        int new_idx=  TREE_HEAD::regi(arrs2.at(0));

        double total_sum_old=0;
        double total_sum_old_p1=0;
        double total_sum_std=0;
        double total_sum_new=0;
        double total_cnt=0;
        double used_cnt=0;

        int step=tss.size()/query_count;

        for (int cnt=0;cnt<query_count;cnt++){
            auto query=tss.at(cnt*step);
            double avg_new=0;
            double avg_old=0;
            double avg_old_p1=0;
            double avg_old_std=0;
            double min_ratio=0;



            int n=0;
            double min_dist=DOUBLE_MAX_VALUE;
            double min_dist_old=DOUBLE_MAX_VALUE;
            for (int i=0;i<tss.size();i++){



                double query_new_obj=TREE_HEAD::OBJ_noramlize(1,query);

                double base_obj=TREE_HEAD::OBJ_noramlize(0,tss.at(i));
                double base_dist=TREE_HEAD::new_dist(tss.at(i),query,0,false);
                double base_obj_p1=TREE_HEAD::OBJ_noramlize(new_idx,tss.at(i));
                double base_dist_p1=TREE_HEAD::new_dist(tss.at(i),query,new_idx,false);
                double new_dist_std=TREE_HEAD::new_dist(tss.at(i),query,0,true);


                double new_obj=TREE_HEAD::OBJ_noramlize(1,tss.at(i));
                double new_dist=TREE_HEAD::new_dist(tss.at(i),query,1, false);

                double real = DistUtil::euclideanDist(query, tss[i]);


                double ex=0;
                double ex2=0;

                if (abs(new_dist-base_dist)<0.001)  {
                    //continue;
                }else{
                    used_cnt++;
                }
                {
                    diff_dist.emplace_back(new_dist-base_dist);
                    diff_dist2.emplace_back(new_dist*new_dist-base_dist*base_dist);
                    diff_obj.emplace_back(base_obj-new_obj);

                    base_obj_list.emplace_back(base_obj);    //
                    base_dist_list.emplace_back(base_dist); //通过base_dist计算谁是最近的序列
                    real_dist_list.emplace_back(real);       //

                }



                if(true){
                    // if (new_obj*2<base_obj){
                    if (real<0.0001) continue;

                    double new_ratio=new_dist/real;     avg_new+=new_ratio;
                    double old_ratio=base_dist/real;    avg_old+=old_ratio;
                    avg_old_p1+=base_dist_p1/real;
                    avg_old_std+=new_dist_std/real;
                    n++;
                    if(new_dist>real*1.0001){  cout<<"new dist bigger than real"<<endl;  }
                    if(base_dist>real){     cout<<"old dist bigger than real"<<endl;    }


                    if (min_dist>new_dist){
                        min_dist=new_dist;
                        used_cnt--;
                        // cout<<i<<endl;
                    }

                    if(min_dist_old>base_dist){
                        min_dist_old=base_dist;
                        min_ratio=min_dist_old/real;
                    }
                }




            }
            total_sum_new+=avg_new;
            total_sum_old+=avg_old;
            total_sum_old_p1+=avg_old_p1;
            total_sum_std+=avg_old_std;
            total_cnt+=n;



            base_obj_list.clear();
            base_dist_list.clear();
            real_dist_list.clear();



            if (flag_print_query_avg){
                double query_base_obj=TREE_HEAD::OBJ_noramlize(0,query);
                cout<<"query_obj: "<<query_base_obj<<endl;
                cout<<" \tQuery ID: "<<cnt<< "\told: "<<avg_old/n<<" \tnew: "<<avg_new/n<< "\tdiff: "<< (avg_new-avg_old)/n<< " min_dist "<<min_dist<<" old_min_dist: "<<min_dist_old<<endl;
                cout<<"\t\t \t"<<" p1:"<<avg_old_p1/n<<"\t std:"<<avg_old_std/n<<"\tmin_ratio: "<<min_ratio<<endl;
                if (min_dist<min_dist_old) cout<<"loose"<<endl;
                if (min_dist>min_dist_old) cout<<"win"<<endl;
            }

            if (avg_old>avg_new){
                //           cout<<"fuck"<<endl;
            }
        }

        analy_series(diff_dist2,diff_obj);
        analy_series(diff_dist,diff_obj);

        cout<<" \tcnt: "<<total_cnt<< "\told: "<<total_sum_old/total_cnt<<" \tnew: "<<total_sum_new/total_cnt<<" \tdiff: "<<(total_sum_new-total_sum_old)/total_cnt<<"\tp1: "<<total_sum_old_p1/total_cnt<<" \tstd: "<<total_sum_std/total_cnt<<"\t used cnt:"<<used_cnt<<endl;
        pw.write("old: "+ to_string(total_sum_old/total_cnt)+"\tnew: "+ to_string(total_sum_new/total_cnt) +"\n");
        pw.safe_close();


    }



    static void exec(int base_seg, int more_seg,int  seed){


        vector<string> names={"ACSF1", "Adiac", "AllGestureWiimoteX", "AllGestureWiimoteY", "AllGestureWiimoteZ", "ArrowHead", "Beef", "BeetleFly", "BirdChicken", "BME", "Car", "CBF", "Chinatown", "ChlorineConcentration", "CinCECGTorso", "Coffee", "Computers", "CricketX", "CricketY", "CricketZ", "Crop", "DiatomSizeReduction", "DistalPhalanxOutlineAgeGroup", "DistalPhalanxOutlineCorrect", "DistalPhalanxTW", "DodgerLoopDay", "DodgerLoopGame", "DodgerLoopWeekend", "Earthquakes", "ECG200", "ECG5000", "ECGFiveDays", "ElectricDevices", "EOGHorizontalSignal", "EOGVerticalSignal", "EthanolLevel", "FaceAll", "FaceFour", "FacesUCR", "FiftyWords", "Fish", "FordA", "FordB", "FreezerRegularTrain", "FreezerSmallTrain", "Fungi", "GestureMidAirD1", "GestureMidAirD2", "GestureMidAirD3", "GesturePebbleZ1", "GesturePebbleZ2", "GunPoint", "GunPointAgeSpan", "GunPointMaleVersusFemale", "GunPointOldVersusYoung", "Ham", "HandOutlines", "Haptics", "Herring", "HouseTwenty", "InlineSkate", "InsectEPGRegularTrain", "InsectEPGSmallTrain", "InsectWingbeatSound", "ItalyPowerDemand", "LargeKitchenAppliances", "Lightning2", "Lightning7", "Mallat", "Meat", "MedicalImages", "MelbournePedestrian", "MiddlePhalanxOutlineAgeGroup", "MiddlePhalanxOutlineCorrect", "MiddlePhalanxTW", "MixedShapesRegularTrain", "MixedShapesSmallTrain", "MoteStrain", "NonInvasiveFetalECGThorax1", "NonInvasiveFetalECGThorax2", "OliveOil", "OSULeaf", "PhalangesOutlinesCorrect", "Phoneme", "PickupGestureWiimoteZ", "PigAirwayPressure", "PigArtPressure", "PigCVP", "PLAID", "Plane", "PowerCons", "ProximalPhalanxOutlineAgeGroup", "ProximalPhalanxOutlineCorrect", "ProximalPhalanxTW", "RefrigerationDevices", "Rock", "ScreenType", "SemgHandGenderCh2", "SemgHandMovementCh2", "SemgHandSubjectCh2", "ShakeGestureWiimoteZ", "ShapeletSim", "ShapesAll", "SmallKitchenAppliances", "SmoothSubspace", "SonyAIBORobotSurface1", "SonyAIBORobotSurface2", "StarLightCurves", "Strawberry", "SwedishLeaf", "Symbols", "SyntheticControl", "ToeSegmentation1", "ToeSegmentation2", "Trace", "TwoLeadECG", "TwoPatterns", "UMD", "UWaveGestureLibraryAll", "UWaveGestureLibraryX", "UWaveGestureLibraryY", "UWaveGestureLibraryZ", "Wafer", "Wine", "WordSynonyms", "Worms", "WormsTwoClass", "Yoga"};
        auto Base_path=R"(C:/Users/admin/Desktop/A2/code3/cmake-build-debug/output_UCR_2018/)";



        if(true){
            for (int i=0;i<names.size();i++) {
                //if (i<32) continue;
                auto path = Base_path + names.at(i) + ".txt";
                auto lines = read_text_matrix((char *) path.data());
                int  length=lines.at(0).size();
                int cnt=lines.size();
                if (length<60) continue;
                if (cnt<100) continue;
                cout << i << " read " << path << " #instances:" << cnt << " #length:" <<length << endl;
                test_tightness2(base_seg,more_seg,lines);
            }

        }




        int ts_count=10000;int ts_length=256; int base_seg_cnt=7;int more_seg_cont=1;
        std::default_random_engine engine;
        //engine.seed(std::chrono::system_clock::now().time_since_epoch().importance());
        engine.seed(seed);

        vector<vector<double>>tss=vector<vector<double>>();
        std::normal_distribution<double> n(0, 1);
        for (long long i=0;i<ts_count;i++){
            double current=n(engine);
            vector<double> data=vector<double>();
            for (long long j=0;j<ts_length;j++){
                double step =n(engine);
                current+=step;
                data.emplace_back(current);

            }
            CZMUTIUL::normalize(data);
            tss.emplace_back(data);
        }
        test_tightness2(base_seg_cnt,more_seg_cont,tss);




    }



    static void test_tightness( int base_seg_cnt,int more_seg_cont,vector<vector<double>> tss){
        double sum=0;
        vector<double> average= PERMU::base_data(tss);
        for (int i=0;i<tss.size();i++){
            tss.at(i)=PERMU::minus__(tss.at(i),average);
        }

        vector<double> tlb_base;
        vector<double> tlb_proposed;

        int better_count=0;
        int real_better_count=0;
        for (int cnt=0;cnt<100;cnt++){
            auto queryTs=tss.at(cnt);
            for (int i=0;i<tss.size();i++){
                double real = DistUtil::euclideanDist(queryTs, tss[i]);
                if(cnt==i) continue;
                if (real<0.001) continue; //nan
                auto tmp=vector<vector<double>>();
                tmp.emplace_back(tss.at(i));
                double  base_line_dist= CZMUTIUL::minDist2node_BASELINE(queryTs, tmp, base_seg_cnt+more_seg_cont);
                double new_sketch_dist= CZMUTIUL::minDist2node_BASELINE(queryTs, tmp, base_seg_cnt);
                double new_sketch_dist_std=CZMUTIUL::minDist2node_BASELINE_only_std(queryTs, tmp,more_seg_cont, base_seg_cnt);
                 double yet_another_dist=CZMUTIUL:: yet_another_minDist2node_BASELINE(queryTs, tmp, base_seg_cnt+more_seg_cont);
                double yet_another_obj= CZMUTIUL::yet_another_OBJ_for_normalized_series(tss[i],base_seg_cnt+more_seg_cont);




                auto old_obj=CZMUTIUL::OBJ_for_normalized_series(tss[i],base_seg_cnt+more_seg_cont);
                auto new_obj=CZMUTIUL::OBJ_for_normalized_series(tss[i],base_seg_cnt);
                if (yet_another_obj<old_obj){
                    cout<<"debug : "<< yet_another_dist -base_line_dist<<endl;
                    sum+=yet_another_dist -base_line_dist;
                }


                double proposed_dist=sqrt(new_sketch_dist*new_sketch_dist+new_sketch_dist_std*new_sketch_dist_std);
                if (old_obj<new_obj*1.1){

                    proposed_dist=base_line_dist;

                }else{
                    if (proposed_dist>base_line_dist){
                        real_better_count++;
                    }
                    better_count++;
                }
                double tlb_base_=base_line_dist/real;
                double tlb_proposed_=proposed_dist/real;
                tlb_base.emplace_back(tlb_base_);
                tlb_proposed.emplace_back(tlb_proposed_);
            }




        }


        cout<<"base line:"<<CalcUtil::avg(tlb_base)<<" proposed: "<< CalcUtil::avg(tlb_proposed)<< " lift up: "<<CalcUtil::avg(tlb_proposed)- CalcUtil::avg(tlb_base) <<endl;
        cout<<"BETTER importance:"<<better_count<<" real better importance: "<<real_better_count<<" better ratio: "<< 1.0*better_count/(100*tss.size())<<endl;
        cout<<"llal:"<<sum/100/tss.size()<<endl;
        cout<<"#################################"<<endl;
        exit(0);
    }

    static void test_tightness2( int base_seg_cnt,int more_seg_cont,vector<vector<double>> tss){
        double sum=0;

        vector<double> average= PERMU::base_data(tss);
        for (int i=0;i<tss.size();i++){
            tss.at(i)=PERMU::minus__(tss.at(i),average);
        }
        vector<double> tlb_base;
        vector<double> tlb_proposed;

        int better_count=0;
        int real_better_count=0;
        for (int cnt=0;cnt<100;cnt++) {
            auto queryTs = tss.at(cnt);
            for (int i = 0; i < tss.size(); i++) {
                double real = DistUtil::euclideanDist(queryTs, tss[i]);
                if (cnt == i) continue;
                if (real < 0.001) continue; //nan
                auto tmp = vector<vector<double>>();
                tmp.emplace_back(tss.at(i));
                double base_line_dist = CZMUTIUL::minDist2node_BASELINE(queryTs, tmp, base_seg_cnt + more_seg_cont);
                double yet_another_dist = CZMUTIUL::yet_another_minDist2node_BASELINE(queryTs, tmp,
                                                                                      base_seg_cnt + more_seg_cont);
                double yet_another_obj = CZMUTIUL::yet_another_OBJ_for_normalized_series(tss[i],
                                                                                         base_seg_cnt + more_seg_cont);

                auto old_obj = CZMUTIUL::OBJ_for_normalized_series(tss[i], base_seg_cnt + more_seg_cont);
                if (yet_another_obj < old_obj) {
                    sum += yet_another_dist - base_line_dist;
                    better_count++;
                    if (yet_another_dist > base_line_dist) {
                        real_better_count++;
                    }
                } else {
                    yet_another_dist = base_line_dist;
                }

                double tlb_base_=base_line_dist/real;
                double tlb_proposed_=yet_another_dist/real;
                tlb_base.emplace_back(tlb_base_);
                tlb_proposed.emplace_back(tlb_proposed_);

            }
        }


        cout<<"base line:"<<CalcUtil::avg(tlb_base)<<" proposed: "<< CalcUtil::avg(tlb_proposed)<< " lift up: "<<CalcUtil::avg(tlb_proposed)- CalcUtil::avg(tlb_base) <<endl;
        cout<<"BETTER importance:"<<better_count<<" real better importance: "<<real_better_count<<" better ratio: "<< 1.0*better_count/(100*tss.size())<<endl;
        cout<<"llal:"<<sum/100/tss.size()<<endl;
        cout<<"#################################"<<endl;
        //exit(0);
    }







    struct Str__ {
        double data;
        double value;
    };



    static bool cmp(Str__ a, Str__ b) {
        return a.value < b.value; //如果是从小到大，将">"变成“<”即可，但是默认的就是升序排列
    }

    static void analy_series(vector<double>value, vector<double> obj){
        vector<Str__> sss=vector<Str__>();
       // cout<<endl<<"llll"<<endl;

        MY_BASIC_FILE pw = MY_BASIC_FILE("./anal");
        pw.open_ascii_append();

        for (int i=0;i<value.size();i++){
            sss.emplace_back(Str__{value.at(i), obj.at(i)});
        }
        sort(sss.begin(),sss.end(),cmp);

        for (int i=0;i<value.size();i++){
            pw.write(to_string(sss.at(i).data)+" ");
        }
        pw.write("\n");



        for (int i=0;i<value.size();i++){
            pw.write(to_string(sss.at(i).value)+" ");
        }
        pw.write("\n");
        pw.safe_close();
    }


//按照真实距离排序，并把距离写到文件上
    static void analy_series_for_the_nearest_series(vector<double>y, vector<double> X){
        vector<Str__> sss=vector<Str__>();

        MY_BASIC_FILE pw = MY_BASIC_FILE("./anal_neaset");
        pw.open_ascii_append();

        for (int i=0; i < y.size(); i++){
            sss.emplace_back(Str__{y.at(i), X.at(i)});//按照 后一个 排序
        }
        sort(sss.begin(),sss.end(),cmp);

        for (int i=0; i < y.size(); i++){
            pw.write(to_string(sss.at(i).data)+" "); //y
        }
        pw.write("\n");

        for (int i=0; i < y.size(); i++){
            pw.write(to_string(sss.at(i).value)+" "); //x
        }
        pw.write("\n");
        pw.safe_close();
    }


};

#endif //MAIN_CPP_TIGHTNESSTESTOR_H
