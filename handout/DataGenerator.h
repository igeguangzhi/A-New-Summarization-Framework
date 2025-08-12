//
// Created by admin on 2024/9/15.
//

#ifndef MAIN_CPP_DATAGENERATOR_H
#define MAIN_CPP_DATAGENERATOR_H


#include <CZMUTLI.h>
#include "./globals.h"
#include "./IO.h"
class DataGenerator{
public:

    static bool IfOutput (long total, long out_put_budget, long current){
        if (total<out_put_budget){
            return true;
        }
        else return current % (total / out_put_budget) == 0;
    }


    //生成正态数据
    static void generate_idd_normal(string outPutDataPath,long long ts_count, long long ts_length,double mean,double sigma,int seed){
        cout<<"generating idd normal data"<< " importance:"<<ts_count<<" global_ts_length:"<<ts_length<<endl;

        std::default_random_engine engine; //引擎
        //engine.seed(std::chrono::system_clock::now().time_since_epoch().importance());
        engine.seed(seed);
        std::normal_distribution<double> n(mean, sigma); //均值, 方差


        MY_BASIC_FILE outFileASCII=MY_BASIC_FILE(string(outPutDataPath)+"_idd_normal.asc");
        outFileASCII.open_ascii_out();

        MY_BASIC_FILE outFileBIN=MY_BASIC_FILE(string(outPutDataPath)+"_idd_normal.win_double_bin");
        outFileBIN.open_out();

        for (long long i=0;i<ts_count;i++){
            if (IfOutput(ts_count, 10, i)){
                cout<<"generating data :\t"<<i*ts_length/1024/1024<<"M\t"<<i*100/ts_count<<"%"<<endl;
            }
            for (long long j=0;j<ts_length;j++){
                double current =n(engine);
                string str_current=to_string(current)+"\t";
                outFileASCII.write(str_current);
                outFileBIN.write(current);
            }
        }

        outFileBIN.safe_close();
        outFileASCII.safe_close();
    }

    //random walk 数据
    static void generate_randow_walk(string outPutDataPath,long long ts_count, long long ts_length,double mean,double sigma,int seed){
        cout<<"generating random walk data"<< " importance:"<<ts_count<<" global_ts_length:"<<ts_length<<endl;

        std::default_random_engine engine; //引擎
        //engine.seed(std::chrono::system_clock::now().time_since_epoch().importance());
        engine.seed(seed);
        std::normal_distribution<double> n(mean, sigma); //均值, 方差


        MY_BASIC_FILE outFileASCII=MY_BASIC_FILE(string(outPutDataPath)+"_idd_normal.asc");
        outFileASCII.open_ascii_out();

        MY_BASIC_FILE outFileBIN=MY_BASIC_FILE(string(outPutDataPath)+"_idd_normal.win_double_bin");
        outFileBIN.open_out();

        for (long long i=0;i<ts_count;i++){
            if (IfOutput(ts_count, 10, i)){
                cout<<"generating data :\t"<<i*ts_length/1024/1024<<"M\t"<<i*100/ts_count<<"%"<<endl;
            }
            double current=n(engine);
            for (long long j=0;j<ts_length;j++){
                double step =n(engine);
                current+=step;
                string str_current=to_string(current)+"\t";
                outFileASCII.write(str_current);
                outFileBIN.write(current);
            }
        }

        outFileBIN.safe_close();
        outFileASCII.safe_close();
    }


    static void trans_ASCII_TO_bin(string inputDataPath, string outPutDataPath, long long ts_count, long long ts_length){

        MY_BASIC_FILE outFileBIN=MY_BASIC_FILE(string(outPutDataPath));
        outFileBIN.open_out();

        MY_BASIC_FILE inFileASCII=MY_BASIC_FILE(inputDataPath);
        inFileASCII.open_ASCII_in();

        for (int i=0;i<ts_count;i++){
            vector<double > current=inFileASCII.read_by_count(ts_length);
            outFileBIN.write(current);
            double mu; double sigma;
            calculate_mu_std(&current[0],0,ts_length,&mu,&sigma);
            if ((abs(mu-0)>=0.01) || (abs(sigma-1)>=0.01)){
                cout<<"the data is not normalized!"<<endl;
                exit(4);
            }
        }
        outFileBIN.safe_close();
    }


    static void trans_ASCII_TO_bin_and_generate_querirs(string inputDataPath, string outPutDataPath, long long ts_count, long long ts_length,int query_size,bool flag_repalce_back=false){

        MY_BASIC_FILE outFileBIN=MY_BASIC_FILE(string(outPutDataPath));
        outFileBIN.open_out();

        MY_BASIC_FILE inFileASCII=MY_BASIC_FILE(inputDataPath);
        inFileASCII.open_ASCII_in();

        int step=(ts_count+query_size)/query_size;

        MY_BASIC_FILE outFileBINQuery=MY_BASIC_FILE(string(outPutDataPath)+"_query");
        outFileBINQuery.open_out();

        for (int i=0;i<ts_count+query_size;i++){
            vector<double > current=inFileASCII.read_by_count(ts_length);
            if (i%step==0){
                outFileBINQuery.write(current);
                if(flag_repalce_back){ //如果放回的话，那么就可以写回去了
                    outFileBIN.write(current);
                }
            }
            else{
                outFileBIN.write(current);
            }
            double mu; double sigma;
            calculate_mu_std(&current[0],0,ts_length,&mu,&sigma);
            if ((abs(mu-0)>=0.01) || (abs(sigma-1)>=0.01)){
                cout<<i<<endl;
                cout<<"the data is not normalized!"<<endl;
                exit(4);
            }
        }
        outFileBIN.safe_close();
        outFileBINQuery.safe_close();
        inFileASCII.safe_close();
    }


    static void reparie(string inputDataPath, string outPutDataPath, long long ts_count, long long ts_length){

        MY_BASIC_FILE outFileBIN=MY_BASIC_FILE(string(outPutDataPath));
        outFileBIN.open_bin_append();

        MY_BASIC_FILE inFileASCII=MY_BASIC_FILE(inputDataPath);
        inFileASCII.open_ASCII_in();

        for (int i=0;i<ts_count;i++){
            vector<double > current=inFileASCII.read_by_count(ts_length);

            for (int i=0;i<current.size();i++){
                double r=1.0*rand()/RAND_MAX-0.5;
                current.at(i)+=r;
            }
            CZMUTIUL::normalize(current);

            outFileBIN.write(current);
            double mu; double sigma;
            calculate_mu_std(&current[0],0,ts_length,&mu,&sigma);
            if ((abs(mu-0)>=0.01) || (abs(sigma-1)>=0.01)){
                cout<<i<<endl;
                cout<<"the data is not normalized!"<<endl;
                exit(4);
            }
        }
        outFileBIN.safe_close();
        inFileASCII.safe_close();
    }




    //random walk 数据
    static void generate_randow_walk_normalize(string outPutDataPath,long long ts_count, long long ts_length,double mean,double sigma,int seed){
        cout<<"generating random walk data"<< " importance:"<<ts_count<<" global_ts_length:"<<ts_length<<endl;

        std::default_random_engine engine; //引擎
        //engine.seed(std::chrono::system_clock::now().time_since_epoch().importance());
        engine.seed(seed);
        std::normal_distribution<double> n(mean, sigma);




        MY_BASIC_FILE outFileASCII=MY_BASIC_FILE(string(outPutDataPath)+"_random_walk_norm.asc");
        outFileASCII.open_ascii_out();

        MY_BASIC_FILE outFileBIN=MY_BASIC_FILE(string(outPutDataPath)+"_random_walk_norm.win_double_bin");
        outFileBIN.open_out();

        for (long long i=0;i<ts_count;i++){
            if (IfOutput(ts_count, 10, i)){
                cout<<"generating data :\t"<<i*ts_length/1024/1024<<"M\t"<<i*100/ts_count<<"%"<<endl;
            }
            double current=n(engine);
            vector<double> data=vector<double>();
            for (long long j=0;j<ts_length;j++){
                double step =n(engine);
                current+=step;
                data.emplace_back(current);
            }
            CZMUTIUL::normalize(data);
            outFileBIN.write(data);
            string str_data="";
            for (auto d: data){
                str_data+= (to_string(d)+"\t");
            }
            outFileASCII.write(str_data);
            //outFileBIN.write(current);

        }

        outFileBIN.safe_close();
        outFileASCII.safe_close();
    }


};

#endif //MAIN_CPP_DATAGENERATOR_H
