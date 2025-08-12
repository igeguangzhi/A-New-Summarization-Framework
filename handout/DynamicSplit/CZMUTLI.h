
//
// Created by admin on 2022/9/20. 
//
#include "../globals.h"
#include "./Sketch.h"
#include "./MYNode.h"
#include "./PERMUTATION.h"
#include "PAM.h"
#include "TREE.h"
#include "SAXUtil.h"
#include "SAXBuffer.h"





#ifndef MAIN_CPP_CZMUTLI_H
#define MAIN_CPP_CZMUTLI_H





class CZMUTIUL{
public:

    static bool normalize(vector<double>& Q){

        double mean;
        double std;
        CalcUtil:calculate_mu_std<double>(&Q[0],0,Q.size(),&mean,&std);

        if (std<1e-10){
            return  false;
        }
        else{
            for( size_t i = 0 ; i < Q.size() ; i++ ){
                Q[i] = (Q[i] - mean)/std;
            }
        }
        return true;

    }




    static double rotation_minDist2node(vector<double>& queryTs, vector<vector<double>>& data2D, vector<NodeSegmentSketch> originalSketch, int index_budget, MYNode* node) {
        vector<double> average= PERMU::base_data(data2D);

        auto points_origin=node->nodeSplitPoints;

        for (int i=0;i<points_origin.size();i++){
            double current_avg=(originalSketch.at(i).indicators.at(0)+originalSketch.at(i).indicators.at(1))/2;
            int start_idx=-1;
            if (i==0){
                start_idx=0;
            }
            else{
                start_idx=points_origin.at(i-1);
            }
            for (int j=start_idx;j<points_origin.at(i);j++){
                average.at(j)=current_avg;
            }
        }


        auto ARR=ARRA::get_arrangement_GREEDY_EVEN(average,index_budget,index_budget);

        vector<double> adjested_query= PERMU::minus__(queryTs,average);
        auto newadjested_query=vector<double>();
        PERMU::set_by_order_T(adjested_query,newadjested_query, ARR.order);

        vector<short>  points= vector<short> ();
        for (auto i:ARR.end){
            points.emplace_back(i+1);
        }


        points=points_origin;


        auto data2Dnew=vector<vector<double>>();

        for(int i=0;i<data2D.size();i++){
            auto A_new=data2D.at(i);
            A_new= PERMU::minus__(A_new,average);
            auto A_ordered=vector<double>();
            PERMU::set_by_order_T(A_new,A_ordered, ARR.order);
            data2Dnew.emplace_back(A_ordered);
        }


        vector<NodeSegmentSketch> nodeSegmentSketches=vector<NodeSegmentSketch>(points.size());
        for (int i=0;i<data2Dnew.size();i++){


            vector<double>shifted_series= data2Dnew.at(i);
            for (int j = 0; j < points.size(); j++) {
                int fromIdx=MYNode::getSegmentStart(points, j);
                int toIdx=MYNode::getSegmentEnd(points, j);
                SeriesSegmentSketch seriesSegmentSketch = Mean_StdSketcher::doSketch(shifted_series, fromIdx, toIdx);

                nodeSegmentSketches.at(j).indicators[0] = max2(nodeSegmentSketches.at(j).indicators[0], seriesSegmentSketch.mean);
                nodeSegmentSketches.at(j).indicators[1] = min2(nodeSegmentSketches.at(j).indicators[1], seriesSegmentSketch.mean);
                nodeSegmentSketches.at(j).indicators[2] = max2(nodeSegmentSketches.at(j).indicators[2], seriesSegmentSketch.std);
                nodeSegmentSketches.at(j).indicators[3] = min2(nodeSegmentSketches.at(j).indicators[3], seriesSegmentSketch.std);
            }
        }


        vector<double> avg;  CalcUtil::avgBySegments(newadjested_query, points,avg);
        vector<double> stdDev;  CalcUtil::devBySegments(newadjested_query, points,stdDev);

        double sum_mean = 0;
        for (int i = 0; i < avg.size(); i++) {
            double tempDist = 0;

            if ((avg[i] - nodeSegmentSketches[i].indicators[0]) * (avg[i] - nodeSegmentSketches[i].indicators[1]) > 0) {
                auto  diff=min2(abs(avg[i] - nodeSegmentSketches[i].indicators[0]), abs(avg[i] - nodeSegmentSketches[i].indicators[1]));
                tempDist += diff*diff;
            }

            //计算序列长度
            int seglength;
            if (i == 0)
                seglength= points[i];
            else
                seglength= points[i] - points[i - 1];

            sum_mean += tempDist * seglength;
        }


        advanced_tree* tree_root= advanced_tree::build_tree(node, index_budget, true);
        for (int i=0;i<data2Dnew.size();i++){
            double real_dist=DistUtil::euclideanDist(newadjested_query,data2Dnew.at(i));
            advanced_tree::update_sketch_mean(data2Dnew.at(i), tree_root);
            advanced_tree::update_sketch_std(data2Dnew.at(i),tree_root);
        }

        fuck_value=0;
        double sum2_m=tree_root->min_dist2_node_mean(tree_root,newadjested_query);
        vector<double> stdQ;  CalcUtil::devBySegments(queryTs, tree_root->split_point, stdQ);
        double sum2_s=tree_root->min_dist2_node_std_linear(tree_root,newadjested_query,tree_root->split_point,stdQ);

        if(sum_mean>1.001*sum2_m){
            cout<<"wrong plan"<<endl;
            exit(4);
        }
        return sqrt(sum2_m+sum2_s);
    }





    static void  updateStatistics( vector<NodeSegmentSketch>& nodeSegmentSketches,vector<double>& timeSeries,vector<short>& nodeSplitPoints,vector<double> & avg_std_) {
        //update_sketch_std nodeSegmentSketches
        for (int i = 0; i < nodeSplitPoints.size(); i++) {
            Mean_StdSketcher::updateSketch(nodeSegmentSketches[i], timeSeries, MYNode::getSegmentStart(nodeSplitPoints, i), MYNode::getSegmentEnd(nodeSplitPoints, i));
        }

        vector<double> std;  CalcUtil::devBySegments(timeSeries, nodeSplitPoints,std);
        double avg_std=0;
        for (int i=0;i<std.size();i++){
            avg_std+=std.at(i)*(MYNode::getSegmentEnd(nodeSplitPoints, i) - MYNode::getSegmentStart(nodeSplitPoints, i));
        }
        avg_std/=timeSeries.size();

        if (avg_std_.at(0)>avg_std){
            avg_std_.at(0)=avg_std;
        }
        if (avg_std_.at(1)<avg_std){
            avg_std_.at(1)=avg_std;
        }

        return;
    }


    static void  updateStatistics( vector<NodeSegmentSketch>& nodeSegmentSketches,vector<double>& timeSeries,vector<short>& nodeSplitPoints) {
        //update_sketch_std nodeSegmentSketches
        for (int i = 0; i < nodeSplitPoints.size(); i++) {
            Mean_StdSketcher::updateSketch(nodeSegmentSketches[i], timeSeries, MYNode::getSegmentStart(nodeSplitPoints, i), MYNode::getSegmentEnd(nodeSplitPoints, i));
        }

        return;
    }


    static double calcuate_ts_to_node_dist_2_mean(vector<NodeSegmentSketch>& nodeSegmentSketches,vector<double>& query,vector<short>& nodeSplitPoints){

        vector<double> avg;  CalcUtil::avgBySegments(query, nodeSplitPoints,avg);
        vector<double> stdDev;  CalcUtil::devBySegments(query, nodeSplitPoints,stdDev);

        double sum_mean = 0;
        for (int i = 0; i < avg.size(); i++) {
            double tempDist = 0;
            if ((avg[i] - nodeSegmentSketches[i].indicators[0]) * (avg[i] - nodeSegmentSketches[i].indicators[1]) > 0) {
                auto  diff=min2(abs(avg[i] - nodeSegmentSketches[i].indicators[0]), abs(avg[i] - nodeSegmentSketches[i].indicators[1]));
                tempDist += diff*diff;
            }


            int seglength;
            if (i == 0)
                seglength= nodeSplitPoints[i];
            else
                seglength= nodeSplitPoints[i] - nodeSplitPoints[i - 1];

            sum_mean += tempDist * seglength;
        }
        return sum_mean;
    }


    static double calcuate_ts_to_node_dist_2(vector<NodeSegmentSketch>& nodeSegmentSketches,vector<double>& query,vector<short>& nodeSplitPoints){

        vector<double> avg;  CalcUtil::avgBySegments(query, nodeSplitPoints,avg);
        vector<double> stdDev;  CalcUtil::devBySegments(query, nodeSplitPoints,stdDev);

        double sum_mean = 0;
        for (int i = 0; i < avg.size(); i++) {
            double tempDist = 0;
            //avg out the range of min mean and max mean
            if ((avg[i] - nodeSegmentSketches[i].indicators[0]) * (avg[i] - nodeSegmentSketches[i].indicators[1]) > 0) {
                auto  diff=min2(abs(avg[i] - nodeSegmentSketches[i].indicators[0]), abs(avg[i] - nodeSegmentSketches[i].indicators[1]));
                tempDist += diff*diff;
            }

            if ((stdDev[i] - nodeSegmentSketches[i].indicators[2]) * (stdDev[i] - nodeSegmentSketches[i].indicators[3]) > 0) {
                auto  diff=min2(abs(stdDev[i] - nodeSegmentSketches[i].indicators[2]), abs(stdDev[i] - nodeSegmentSketches[i].indicators[3]));
                tempDist += diff*diff;
            }


            int seglength;
            if (i == 0)
                seglength= nodeSplitPoints[i];
            else
                seglength= nodeSplitPoints[i] - nodeSplitPoints[i - 1];

            sum_mean += tempDist * seglength;
        }
        return sum_mean;
    }


    static double calcuate_ts_to_node_dist_2(vector<NodeSegmentSketch>& nodeSegmentSketches,vector<double>& query,vector<short>& nodeSplitPoints,vector<double> avg_std){

        vector<double> avg;  CalcUtil::avgBySegments(query, nodeSplitPoints,avg);
        vector<double> stdDev;  CalcUtil::devBySegments(query, nodeSplitPoints,stdDev);

        double sum_mean = 0;
        double sum_std=0;
        for (int i = 0; i < avg.size(); i++) {
            double tempDist_mean = 0; double tempDist_std=0;
            //avg out the range of min mean and max mean
            if ((avg[i] - nodeSegmentSketches[i].indicators[0]) * (avg[i] - nodeSegmentSketches[i].indicators[1]) > 0) {
                auto  diff=min2(abs(avg[i] - nodeSegmentSketches[i].indicators[0]), abs(avg[i] - nodeSegmentSketches[i].indicators[1]));
                tempDist_mean += diff*diff;
            }

            if ((stdDev[i] - nodeSegmentSketches[i].indicators[2]) * (stdDev[i] - nodeSegmentSketches[i].indicators[3]) > 0) {
                auto  diff=min2(abs(stdDev[i] - nodeSegmentSketches[i].indicators[2]), abs(stdDev[i] - nodeSegmentSketches[i].indicators[3]));
                tempDist_std += diff*diff;
            }


            int seglength;
            if (i == 0)
                seglength= nodeSplitPoints[i];
            else
                seglength= nodeSplitPoints[i] - nodeSplitPoints[i - 1];

            sum_mean += tempDist_mean * seglength;
            sum_std  += tempDist_std * seglength;
        }

        double avg_std_query=0;
        for (int i=0;i<stdDev.size();i++){
            avg_std_query+= stdDev.at(i) * (MYNode::getSegmentEnd(nodeSplitPoints, i) - MYNode::getSegmentStart(nodeSplitPoints, i));
        }
        avg_std_query/=query.size();

        double new_sum_std=0;

        if ((avg_std.at(0) - avg_std_query) * (avg_std.at(1) - avg_std_query) > 0) {
            auto  diff=min2(abs(avg_std.at(0) - avg_std_query), abs(avg_std.at(1) - avg_std_query));
            new_sum_std =query.size()* diff*diff;
        }


        if (new_sum_std>sum_std){
            sum_std=new_sum_std;
        }


        return sum_mean+sum_std;
    }


    static double split_node_rotation_minDist2node_not_as_good_as_edge_streagy(vector<double>& queryTs, vector<vector<double>>& data2D, vector<NodeSegmentSketch> originalSketch, int index_budget, MYNode* node) {

        auto points_origin=node->nodeSplitPoints;
        auto points=points_origin;
        auto data2Dnew=data2D;
        auto newadjested_query=queryTs;


        vector<double> average= PERMU::base_data(data2D);

        /*
        for (int i=0;i<points_origin.size();i++){
            double current_avg=(originalSketch.at(i).indicators.at(0)+originalSketch.at(i).indicators.at(1))/2;
            int start_idx=-1;
            if (i==0){
                start_idx=0;
            }
            else{
                start_idx=points_origin.at(i-1);
            }
            for (int j=start_idx;j<points_origin.at(i);j++){
                average.at(j)=current_avg;
            }
        }
         */



        auto ARR=ARRA::get_arrangement_GREEDY_EVEN(average,index_budget,index_budget);

        vector<double> adjested_query= PERMU::minus__(queryTs,average);
        newadjested_query=vector<double>();
        PERMU::set_by_order_T(adjested_query,newadjested_query, ARR.order);


        data2Dnew=vector<vector<double>>();

        for(int i=0;i<data2D.size();i++){
            auto A_new=data2D.at(i);
            A_new= PERMU::minus__(A_new,average);
            auto A_ordered=vector<double>();
            PERMU::set_by_order_T(A_new,A_ordered, ARR.order);
            data2Dnew.emplace_back(A_ordered);
        }



        vector<NodeSegmentSketch> nodeSegmentSketches=vector<NodeSegmentSketch>(points.size());
        for (int i=0;i<data2Dnew.size();i++){
            updateStatistics(nodeSegmentSketches,data2Dnew.at(i),points);
        }
        double  sum_2_old= calcuate_ts_to_node_dist_2(nodeSegmentSketches,newadjested_query,points);



        int threshold=10;
        global_list.clear(); GlobalNodeID=0;
        MYNode*  root= IndexBuilder::CZM_in_memory_bulid_index(data2Dnew, threshold, node, false);

        auto  ret_sketches =vector<vector<NodeSegmentSketch>>();
        auto ret_points=vector<vector<short>>();
        root->CZM_get_all_leaf_sketch(ret_sketches, ret_points);




        double sum_2_split=DOUBLE_MAX_VALUE;
        int count=ret_sketches.size();

        for (int i=0;i<count;i++){
            double tmp= calcuate_ts_to_node_dist_2(ret_sketches.at(i),newadjested_query,ret_points.at(i));
            if (tmp<sum_2_split){
                sum_2_split=tmp;
            }
        }


        /*
        if (sum_2_old>sum_2_split){
            cout<<"not correct calcuation"<<endl;
            exit(4);
        }
         */
        MYNode::release_memory(root);


        return sqrt(sum_2_split);
    }










    //计算经过均值调整之后的序列的下界如何
    static double fail_split_node_rotation_minDist2node(vector<double>& queryTs, vector<vector<double>>& data2D, vector<NodeSegmentSketch> originalSketch, int index_budget, MYNode* node) {
        vector<double> average= PERMU::base_data(data2D);

        auto points_origin=node->nodeSplitPoints;

        /*
        for (int i=0;i<points_origin.size();i++){
            double current_avg=(originalSketch.at(i).indicators.at(0)+originalSketch.at(i).indicators.at(1))/2;
            int start_idx=-1;
            if (i==0){
                start_idx=0;
            }
            else{
                start_idx=points_origin.at(i-1);
            }
            for (int j=start_idx;j<points_origin.at(i);j++){
                average.at(j)=current_avg;
            }
        }
*/


        vector<short>  points= vector<short> (); // node 里面只包括每个segment的 end 部分！！！！
        vector<double> adjested_query;
        vector<double> newadjested_query;



        auto data2Dnew=vector<vector<double>>();

        points=points_origin;
        data2Dnew=data2D;
        newadjested_query=queryTs;



        //修正之后的均值和方差的值
        vector<NodeSegmentSketch> nodeSegmentSketches=vector<NodeSegmentSketch>(points.size());
        for (int i=0;i<data2Dnew.size();i++){
            updateStatistics(nodeSegmentSketches,data2Dnew.at(i),points);
        }


        double sum_mean= calcuate_ts_to_node_dist_2_mean(nodeSegmentSketches,newadjested_query,points);
        double  sum_2_old= calcuate_ts_to_node_dist_2(nodeSegmentSketches,newadjested_query,points);






        vector<int> important_pos=vector<int>();
        for (int i=0;i<data2Dnew.size();i++){
            vector<double> avg;  CalcUtil::avgBySegments(data2Dnew.at(i), points,avg);
            vector<double> stdDev;  CalcUtil::devBySegments(data2Dnew.at(i), points,stdDev);
            for (int j=0;j<avg.size();j++){
                if (abs(avg.at(j)-nodeSegmentSketches.at(j).indicators.at(0))<0.0001 || abs(avg.at(j)-nodeSegmentSketches.at(j).indicators.at(1))<0.0001 ){
                    if(find(important_pos.begin(),important_pos.end(),i)==important_pos.end()){
                        important_pos.emplace_back(i);
                    }

                }
                if(abs(stdDev.at(j)-nodeSegmentSketches.at(j).indicators.at(2))<0.0001    || abs(stdDev.at(j)-nodeSegmentSketches.at(j).indicators.at(3))<0.0001 ){
                    if(find(important_pos.begin(),important_pos.end(),i)==important_pos.end()){
                        important_pos.emplace_back(i);
                    }
                }
            }
        }


        int count=20;
        if (data2D.size()<count){
            count=data2D.size();
        }
        count=important_pos.size();
        vector<vector<NodeSegmentSketch>> list_of_sketches=vector<vector<NodeSegmentSketch>>(count,vector<NodeSegmentSketch>(points.size()));

        vector<vector<double>> list_sum_avg=vector<vector<double>>(important_pos.size(),vector<double>(2,0));
        for(int i=0;i<list_sum_avg.size();i++){
            list_sum_avg.at(i).at(0)=DOUBLE_MAX_VALUE;
            list_sum_avg.at(i).at(1)=DOUBLE_Min_VALUE;
        }


        for (int i=0; i < count; i++){
            updateStatistics(list_of_sketches.at(i), data2Dnew.at(important_pos.at(i)), points,list_sum_avg.at(i));
        }

        double sum_2_split=DOUBLE_MAX_VALUE;





        for (int i=0; i < data2Dnew.size(); i++){
            int best_base_idx=-1;
            double bsf=DOUBLE_MAX_VALUE;

            for (int j=0;j<count;j++){

                vector<double> avg1;  CalcUtil::avgBySegments(data2Dnew.at(important_pos.at(j)), points,avg1);
                vector<double> avg2; CalcUtil::avgBySegments(data2Dnew.at(i), points,avg2);

                vector<double> std1; CalcUtil::devBySegments(data2Dnew.at(important_pos.at(j)), points,std1);
                vector<double> std2; CalcUtil::devBySegments(data2Dnew.at(i), points,std2);

                 double tmp_dist=0;

                 for(int k=0;k<points.size();k++){
                     int fromIdx=MYNode::getSegmentStart(points, k);
                     int toIdx=MYNode::getSegmentEnd(points, k);
                     int length=toIdx-fromIdx;
                     tmp_dist+=pow(avg1.at(k)-avg2.at(k),2)*length;
                 }

                if (bsf>tmp_dist){
                    bsf=tmp_dist;
                    best_base_idx=j;
                }
            }
            updateStatistics(list_of_sketches.at(best_base_idx), data2Dnew.at(i), points,list_sum_avg.at(best_base_idx));
        }

        for (int i=0;i<count;i++){
            double tmp= calcuate_ts_to_node_dist_2(list_of_sketches.at(i),newadjested_query,points,list_sum_avg.at(i));
            if (tmp<sum_2_split){
                sum_2_split=tmp;
            }
        }





        if (sum_2_old>sum_2_split){
            cout<<"not correct calcuation"<<endl;
            exit(4);
        }

        cout<<"number of floats per series:"<<important_pos.size()*points.size()*4*1.0/data2Dnew.size()<<"\tseries importance: "<<data2Dnew.size()<<"\tavg series: "<<data2Dnew.size()/important_pos.size()<<endl;

        return sqrt(sum_2_split);
    }



    //计算经过均值调整之后的序列的下界如何
    static double rotation_sketch_minDist2node(vector<double>& queryTs, vector<vector<double>>& data2D, vector<NodeSegmentSketch> originalSketch) {

        vector<double> average= PERMU::base_data(data2D);

        auto ARR=ARRA::get_arrangement_GREEDY_DEEP_OPT_FIX(average,8);

        vector<short>  points= vector<short> ();
        for (auto i:ARR.end){
            points.emplace_back(i+1);
        }


        vector<double> adjested_query= PERMU::minus__(queryTs,average);
        auto newadjested_query=vector<double>();
        PERMU::set_by_order_T(adjested_query,newadjested_query, ARR.order);


        auto data2Dnew=vector<vector<double>>();

        for(int i=0;i<data2D.size();i++){
            auto A_new=data2D.at(i);
            A_new= PERMU::minus__(A_new,average);
            auto A_ordered=vector<double>();
            PERMU::set_by_order_T(A_new,A_ordered, ARR.order);
            data2Dnew.emplace_back(A_ordered);
        }

        //直接使用sketch！！！

        vector<double> ts_avg;
        vector<double> ts_std;

        vector<double> avg;  CalcUtil::avgBySegments(newadjested_query, points,avg);
        vector<double> stdDev;  CalcUtil::devBySegments(newadjested_query, points,stdDev);


        double min_dist=DOUBLE_MAX_VALUE;
        for (int cont=0;cont<data2D.size();cont++){
            vector<double> ts_avg; CalcUtil::avgBySegments(data2Dnew.at(cont), points,ts_avg);
            vector<double> ts_std; CalcUtil::devBySegments(data2Dnew.at(cont), points,ts_std);

            double sum = 0;
            for (int i = 0; i < avg.size(); i++) {

                double tempDist = 0;
                auto diff=ts_avg.at(i)-avg.at(i);
                tempDist += diff*diff;

                int seglength;
                if (i == 0)
                    seglength= points[i];
                else
                    seglength= points[i] - points[i - 1];
                sum += tempDist * seglength;
            }
            sum = sqrt(sum);

            double  real_dist=DistUtil::euclideanDist(queryTs,data2D.at(cont));
            //double  real_dist2=DistUtil::euclideanDist(newadjested_query,data2Dnew.at(cont));
            if (sum>real_dist){
                cout<<"FUKD DIST"<<endl;
                exit(4);
            }

            if (min_dist>sum){
                min_dist=sum;
            }
        }


        return min_dist;
    }


    static double OBJ_for_normalized_series(vector<double>& queryTs,int seg_count){
        int tsLength=queryTs.size();
        int avgLegnth = tsLength / seg_count;
        auto points = vector<short>(seg_count);
        for (int i = 0; i < points.size(); i++) {
            points[i] = (short) ((i + 1) * avgLegnth);
        }

        //set the last one
        points[points.size() - 1] = (short) tsLength;
        vector<double> avg;  CalcUtil::avgBySegments(queryTs, points,avg);
        double ret=tsLength*1;
        for (int i=0;i<avg.size();i++){
            ret-=MYNode::getSegmentLength(points,i)*pow(avg.at(i),2);
        }
        return ret;

    }


    static double yet_another_OBJ_for_normalized_series(vector<double>& queryTs,int seg_count){
        int tsLength=queryTs.size();
        int avgLegnth = tsLength / seg_count;
        avgLegnth+=avgLegnth/(2*seg_count);

        auto points = vector<short>(seg_count);
        for (int i = 0; i < points.size(); i++) {
            points[i] = (short) ((i + 1) * avgLegnth);
        }

        //set the last one
        points[points.size() - 1] = (short) tsLength;
        vector<double> avg;  CalcUtil::avgBySegments(queryTs, points,avg);
        double ret=tsLength*1;
        for (int i=0;i<avg.size();i++){
            ret-=MYNode::getSegmentLength(points,i)*pow(avg.at(i),2);
        }

        /*
        for (int i=0;i<points.size();i++){
            points.at(i)-=avgLegnth/2;
        }
        points.emplace_back(tsLength);


        vector<double> avg;  CalcUtil::avgBySegments(queryTs, points,avg);
        double ret=tsLength*1;
        for (int i=1;i<avg.size()-1;i++){
            ret-=MYNode::getSegmentLength(points,i)*pow(avg.at(i),2);
        }
        double avg_=(avg.at(0)+ avg.at(avg.size()-1))/2;
        ret-= avgLegnth*avg_*avg_;
         */
        return ret;

    }


    //使用PAA方法的baseline
    static double minDist2node_BASELINE(vector<double>& queryTs, vector<vector<double>>& data2D, int seg_count) {

        int tsLength=queryTs.size();
        int avgLegnth = tsLength / seg_count;
        auto points = vector<short>(seg_count);
        for (int i = 0; i < points.size(); i++) {
            points[i] = (short) ((i + 1) * avgLegnth);
        }

        //set the last one
        points[points.size() - 1] = (short) tsLength;

        vector<double> ts_avg;
        vector<double> avg;  CalcUtil::avgBySegments(queryTs, points,avg);
        //vector<double> stdDev;  CalcUtil::devBySegments(queryTs, points,stdDev);

        double min_dist=DOUBLE_MAX_VALUE;
        for (int cont=0;cont<data2D.size();cont++){
            vector<double> ts_avg; CalcUtil::avgBySegments(data2D.at(cont), points,ts_avg);
            //vector<double> ts_std; CalcUtil::devBySegments(data2D.at(cont), points,ts_std);



            double sum = 0;
            for (int i = 0; i < avg.size(); i++) {

                double tempDist = 0;
                auto diff=ts_avg.at(i)-avg.at(i);
                tempDist += diff*diff;


                int seglength;
                if (i == 0)
                    seglength= points[i];
                else
                    seglength= points[i] - points[i - 1];
                sum += tempDist * seglength;
            }
            sum = sqrt(sum);

            if(false){
                double  real_dist=DistUtil::euclideanDist(queryTs,data2D.at(cont));
                if (sum>real_dist){
                    cout<<"FUKD DIST"<<endl;
                    exit(4);
                }
            }

            if (min_dist>sum){
                min_dist=sum;
            }
        }
        return min_dist;
    }





    //使用PAA方法的baseline
    static double yet_another_minDist2node_BASELINE(vector<double>& queryTs, vector<vector<double>>& data2D, int seg_count) {

        int tsLength=queryTs.size();
        int avgLegnth = tsLength / seg_count;
        avgLegnth+=avgLegnth/(2*seg_count);
        auto points = vector<short>(seg_count);
        for (int i = 0; i < points.size(); i++) {
            points[i] = (short) ((i + 1) * avgLegnth);
        }

        //set the last one
        points[points.size() - 1] = (short) tsLength;

        /*
        for (int i=0;i<points.size();i++){
            points.at(i)-=(avgLegnth/2);
        }

        points.emplace_back(tsLength);
         */

        vector<double> ts_avg;
        vector<double> avg;  CalcUtil::avgBySegments(queryTs, points,avg);


        double min_dist=DOUBLE_MAX_VALUE;
        for (int cont=0;cont<data2D.size();cont++){
            vector<double> ts_avg; CalcUtil::avgBySegments(data2D.at(cont), points,ts_avg);

//掐头去尾
            double sum = 0;
            for (int i = 0; i < avg.size(); i++) {
                double tempDist = 0;
                auto diff=ts_avg.at(i)-avg.at(i);
                tempDist += diff*diff;

                int seglength;
                if (i == 0)
                    seglength= points[i];
                else
                    seglength= points[i] - points[i - 1];
                sum += tempDist * seglength;
            }



            //
            /*
            int combined_seg_size=points.at(0)+points.at(points.size()-1)-points.at(points.size()-2);
            double combined_query_avg=(avg.at(0)+avg.at(points.size()-1))/2;
            double combined_ts_avg=(ts_avg.at(0)+ts_avg.at(points.size()-1))/2;
            sum+=(combined_query_avg-combined_ts_avg)*combined_seg_size;
*/
            sum = sqrt(sum);

            if(false){
                double  real_dist=DistUtil::euclideanDist(queryTs,data2D.at(cont));
                if (sum>real_dist){
                    cout<<"FUKD DIST"<<endl;
                    exit(4);
                }
            }

            if (min_dist>sum){
                min_dist=sum;
            }
        }
        return min_dist;
    }



    //使用PAA方法的baseline
    static double minDist2node_BASELINE_only_std(vector<double>& queryTs, vector<vector<double>>& data2D, int short_seg_cnt, int total_seg_cnt ) {

        int tsLength=queryTs.size();
        int avgLegnth = tsLength / total_seg_cnt;
        auto points = vector<short>(total_seg_cnt);
        for (int i = 0; i < points.size(); i++) {
            points[i] = (short) ((i + 1) * avgLegnth);
        }

        //set the last one
        points[points.size() - 1] = (short) tsLength;

        vector<double> ts_avg;
        vector<double> avgQ;  CalcUtil::avgBySegments(queryTs, points, avgQ);
        vector<double> stdQ;  CalcUtil::devBySegments(queryTs, points, stdQ);

int k=total_seg_cnt/short_seg_cnt;

        auto short_points = vector<short>(short_seg_cnt);
        for (int i = 0; i < short_points.size(); i++) {
            short_points[i] =points.at(k*i);
        }
        short_points[short_points.size() - 1] = (short) tsLength;


        vector<double> stdQ_short=vector<double>();
        for (int i=0;i<short_seg_cnt;i++){
            double avg_std=0;
            int from=MYNode::getSegmentStart(short_points, i);
            int to=MYNode::getSegmentEnd(short_points, i);
            for (int j=0;j<points.size();j++){
                int fromIdx=MYNode::getSegmentStart(points,j);
                int toIdx=MYNode::getSegmentEnd(points,j);
                if (toIdx<=from) continue;
                if (fromIdx>=to) break;
                avg_std+= stdQ[j] * (toIdx - fromIdx);
            }
            avg_std/=(to-from);
            stdQ_short.emplace_back(avg_std);
        }


        double min_dist=DOUBLE_MAX_VALUE;
        for (int cont=0;cont<data2D.size();cont++){
            vector<double> ts_avg; CalcUtil::avgBySegments(data2D.at(cont), points,ts_avg);
            vector<double> ts_std; CalcUtil::devBySegments(data2D.at(cont), points,ts_std);

            vector<double> std_ts_short=vector<double>();

            for (int i=0;i<short_seg_cnt;i++){
                double avg_std=0;
                int from=MYNode::getSegmentStart(short_points, i);
                int to=MYNode::getSegmentEnd(short_points, i);
                for (int j=0;j<points.size();j++){
                    int fromIdx=MYNode::getSegmentStart(points,j);
                    int toIdx=MYNode::getSegmentEnd(points,j);
                    if (toIdx<=from) continue;
                    if (fromIdx>=to) break;
                    avg_std+= ts_std[j] * (toIdx - fromIdx);
                }
                avg_std/=(to-from);
                std_ts_short.emplace_back(avg_std);
            }

            double sum = 0;
            for (int i = 0; i <stdQ_short.size(); i++) {
                auto diff= stdQ_short.at(i) - std_ts_short.at(i);
                double tempDist = diff*diff;

                int seglength;
                if (i == 0)
                    seglength= short_points[i];
                else
                    seglength= short_points[i] - short_points[i - 1];
                sum += tempDist * seglength;
            }
            sum = sqrt(sum);

            if (min_dist>sum){
                min_dist=sum;
            }
        }
        return min_dist;
    }



    //使用PAA方法的baseline
    static double minDist2node_BASELINE_SAX(vector<double>& queryTs, vector<vector<double>>& data2D, int seg_count) {

        int tsLength=queryTs.size();
        int avgLegnth = tsLength / seg_count;
        auto points = vector<short>(seg_count);
        for (int i = 0; i < points.size(); i++) {
            points[i] = (short) ((i + 1) * avgLegnth);
        }

        //set the last one
        points[points.size() - 1] = (short) tsLength;

        vector<double> ts_avg;
        vector<double> avg;  CalcUtil::avgBySegments(queryTs, points,avg);
        //vector<double> stdDev;  CalcUtil::devBySegments(queryTs, points,stdDev);

        double min_dist=DOUBLE_MAX_VALUE;
        for (int cont=0;cont<data2D.size();cont++){
            vector<double> ts_avg; CalcUtil::avgBySegments(data2D.at(cont), points,ts_avg);
            auto sax=SAX::sax_from_paa(ts_avg,seg_count);
            double sum = 0;
            for (int i = 0; i < avg.size(); i++) {

                //cout<<ts_avg.at(i)<<"   "<<avg.at(i)<<endl;

                double tempDist = SAX::minidist2_double_to_isax(avg.at(i),sax.at(i));
               // double checker=pow(ts_avg.at(i)-avg.at(i),2);

                int seglength;

                if (i == 0)
                    seglength= points[i];
                else
                    seglength= points[i] - points[i - 1];
                sum += tempDist * seglength;
            }
            sum = sqrt(sum);

            if (min_dist>sum){
                min_dist=sum;
            }
        }
        return min_dist;
    }

    //使用PAAX方法的baseline
    static double minDist2node_PAAX_SAX(vector<double>& queryTs, vector<vector<double>>& data2D, int seg_count) {

//均值部分的SAX
        auto points = global_sax_points;
        vector<double> avgQ;  CalcUtil::avgBySegments(queryTs, points, avgQ);
        double min_dist=DOUBLE_MAX_VALUE;

        auto short_points = global_short_sax_points;
        vector<double> stdQ;  CalcUtil::devBySegments(queryTs, points, stdQ);
        vector<double> stdQ_short=vector<double>();


        for (int i=0;i<global_short_sax_length;i++){
            double avg_std=0;
            int from=MYNode::getSegmentStart(short_points, i);
            int to=MYNode::getSegmentEnd(short_points, i);
            for (int j=0;j<points.size();j++){
                int fromIdx=MYNode::getSegmentStart(points,j);
                int toIdx=MYNode::getSegmentEnd(points,j);
                if (toIdx<=from) continue;
                if (fromIdx>=to) break;
                avg_std+= stdQ[j] * (toIdx - fromIdx);
            }
            avg_std/=(to-from);
            stdQ_short.emplace_back(avg_std);
        }



        for (int cont=0;cont<data2D.size();cont++){
            vector<double> ts_avg; CalcUtil::avgBySegments(data2D.at(cont), points,ts_avg);
            auto sax=SAX::sax_from_paa(ts_avg,seg_count);
            double sum2_mean = 0;
            for (int i = 0; i < avgQ.size(); i++) {
                double tempDist = SAX::minidist2_double_to_isax(avgQ.at(i), sax.at(i));
                int seglength;
                if (i == 0)
                    seglength= points[i];
                else
                    seglength= points[i] - points[i - 1];
                sum2_mean += tempDist * seglength;
            }


            vector<double> ts_std; CalcUtil::devBySegments(data2D.at(cont), points, ts_std);
            vector<double> std_short=vector<double>();

            for (int i=0;i<global_short_sax_length;i++){
                double avg_std=0;
                int from=MYNode::getSegmentStart(short_points, i);
                int to=MYNode::getSegmentEnd(short_points, i);
                for (int j=0;j<points.size();j++){
                    int fromIdx=MYNode::getSegmentStart(points,j);
                    int toIdx=MYNode::getSegmentEnd(points,j);
                    if (toIdx<=from) continue;
                    if (fromIdx>=to) break;
                    avg_std+= ts_std[j] * (toIdx - fromIdx);
                }
                avg_std/=(to-from);
                std_short.emplace_back(avg_std);
            }

            auto std_short_sax=SAX::sax_from_paa(std_short,std_short.size());

            double sum2_std = 0;
            for (int i = 0; i < stdQ_short.size(); i++) {
                double tempDist = SAX::minidist2_double_to_isax(stdQ_short.at(i), std_short_sax.at(i));
                int seglength;
                if (i == 0)
                    seglength= short_points[i];
                else
                    seglength= short_points[i] - short_points[i - 1];
                sum2_std += tempDist * seglength;
            }



            if (min_dist > sum2_mean+sum2_std){
                min_dist=sum2_mean+sum2_std;
            }
        }

        return sqrt(min_dist);
    }


    //计算经过均值调整之后的序列的下界如何
    static double rotation_sketch_USING_OPT_PAM(vector<double>& queryTs, vector<vector<double>>& data2D, vector<NodeSegmentSketch> originalSketch) {
        //减去均值
        vector<double> average= PERMU::base_data(data2D);
        auto new_data_set=data2D;
        for (int i=0;i<new_data_set.size();i++){
            new_data_set.at(i)=PERMU::minus__(new_data_set.at(i),average);
        }

        //计算最好的arrangement
        vector<ARRANGEMENT> ARR_set=vector<ARRANGEMENT>();

        int clusters=1;
        int times=1;
        int index_cost=5;

        auto ARR_center=vector<ARRANGEMENT>();
        ARR_center= PAMALG::PAM( new_data_set, clusters, times,index_cost);



        auto group_list=vector<vector<vector<double>>>(ARR_center.size());
        auto ARR_index_list=vector<int>();

        for(int i=0; i < new_data_set.size(); i++){
            int index=ARRA::find_opt_ARR_in_set( ARR_center, new_data_set.at(i));
            ARR_index_list.emplace_back(index);
            group_list.at(index).emplace_back(i);
        }


        //计算base points
        int segmentSize=index_cost; int tsLength=queryTs.size();
        int avgLegnth = tsLength / segmentSize;
        auto points2 = vector<short>(segmentSize);
        for (int i = 0; i < points2.size(); i++) {
            points2[i] = (short) ((i + 1) * avgLegnth);
        }

        points2[points2.size() - 1] = (short) tsLength;

        //转换成ARRANG
        ARRANGEMENT base_arr;

        for (int i=0;i<points2.size();i++){
            base_arr.end.emplace_back(points2.at(i)-1);
        }

        base_arr.start.emplace_back(0);
        for(int i=0;i<points2.size()-1;i++){
            base_arr.start.emplace_back(base_arr.end.at(i)+1);
        }

        for (int i=0;i<data2D.at(0).size();i++){
            base_arr.order.emplace_back(i);
        }

        for(int i=0;i<points2.size();i++){
            base_arr.length.emplace_back(base_arr.end.at(i)-base_arr.start.at(i)+1);
        }





        //只能为每个 序列单独计算
        double min_dist=DOUBLE_MAX_VALUE;
        for (int cont=0;cont<data2D.size();cont++){

            ARRANGEMENT currarrangement=ARR_center.at(ARR_index_list.at(cont));

            double obj1= ARRA::Obj_unsorted(new_data_set.at(cont),currarrangement);
            double obj2= ARRA::Obj_unsorted(new_data_set.at(cont),base_arr);

            auto best_arrangement=ARRA::get_arrangement_GREEDY_DEEP_OPT_FIX(new_data_set.at(cont),index_cost-1);
            double obj3= ARRA::Obj_unsorted(new_data_set.at(cont),best_arrangement);
            currarrangement=best_arrangement;
            ARRA::order_to_binary(best_arrangement);

            //currarrangement=base_arr;
            if(obj2<obj1){

            }
            else{
                PAM_BETTER_COUNT++;
               // cout<<"using"<<endl;
            }



            vector<short>  points= vector<short> (); // node 里面只包括每个segment的 end 部分！！！！
            for (int i=0;i<currarrangement.end.size();i++){
                points.emplace_back(currarrangement.end.at(i)+1);
            }

            //处理query
            vector<double> adjested_query= PERMU::minus__(queryTs,average);
            auto newadjested_query=vector<double>();
            PERMU::set_by_order_T(adjested_query,newadjested_query, currarrangement.order);

            //处理data
            auto A_new=data2D.at(cont);
            A_new= PERMU::minus__(A_new,average);
            auto A_ordered=vector<double>();
            PERMU::set_by_order_T(A_new,A_ordered, currarrangement.order);


            vector<double> avg;  CalcUtil::avgBySegments(newadjested_query, points,avg);
            vector<double> ts_avg; CalcUtil::avgBySegments(A_ordered, points,ts_avg);

            vector<double> std; CalcUtil::devBySegments(newadjested_query,points,std);
            vector<double>ts_std; CalcUtil::devBySegments(A_ordered, points,ts_std);

            double max_std=*max_element(ts_std.begin(),ts_std.end());
            double avg_std=0;
            for (int i=0;i<ts_std.size();i++){
                avg_std+=ts_std.at(i)*currarrangement.length.at(i);

            }
            avg_std/=data2D.at(0).size();

            double avg_query_std=0;
            for (int i=0;i<ts_std.size();i++){
                avg_query_std+=std.at(i)*currarrangement.length.at(i);

            }
            avg_query_std/=data2D.at(0).size();

            double  test1=data2D.at(0).size()*pow(avg_query_std-avg_std,2);
            double test=0;

            double sum = 0;
            for (int i = 0; i < avg.size(); i++) {

                double tempDist = 0;
                double tempDist2=0;
                auto diff=ts_avg.at(i)-avg.at(i);
                tempDist += diff*diff;

                if (std.at(i)>max_std){
                    auto diff2=ts_std.at(i)-max_std;

                    tempDist2 += diff2*diff2;
                    test+=tempDist2;
                }

                int seglength;
                if (i == 0)
                    seglength= points[i];
                else
                    seglength= points[i] - points[i - 1];
                sum += tempDist * seglength;
                //sum +=tempDist2*seglength;
            }
            sum+=test1;
            sum = sqrt(sum);
            double  real_dist2=DistUtil::euclideanDist(A_ordered,newadjested_query);
            double  real_dist=DistUtil::euclideanDist(queryTs,data2D.at(cont));
            if (sum>real_dist){
                cout<<"FUKD DIST"<<endl;
                exit(4);
            }

            if (min_dist>sum){
                min_dist=sum;
            }
        }


        return min_dist;
    }

//没有明显的统计意义原来打算是通过边界和点之间的扮戏
    static vector<double> calcualte_dist_to_deges(vector<vector<double>>& data2D, vector<NodeSegmentSketch>& originalSketch,vector<short>& points){

        auto ret=vector<double>();
        auto dist_list=vector<double>();
        for (int i=0;i<data2D.size();i++){
            vector<double> avg;  CalcUtil::avgBySegments(data2D.at(i), points,avg);
            vector<double> stdDev;  CalcUtil::devBySegments(data2D.at(i), points,stdDev);

            double min_dist=DOUBLE_MAX_VALUE;
            for (int i=0;i<originalSketch.size();i++){
                double  dist=min2(abs(originalSketch.at(i).indicators[0]-avg.at(i)), abs(originalSketch.at(i).indicators[1]-avg.at(i)));
                if (min_dist>dist){
                    min_dist=dist;
                }

                double dist2=min2(abs(originalSketch.at(i).indicators[2]-stdDev.at(i)),  abs(originalSketch.at(i).indicators[3]-stdDev.at(i)));
                if (min_dist>dist2){
                    min_dist=dist;
                }
            }

            dist_list.emplace_back(min_dist);
        }
        auto sorted_list=dist_list;
        sort(sorted_list.begin(),sorted_list.end());


        for(int i=0;i<data2D.size();i++){
            auto it=find(sorted_list.begin(),sorted_list.end(),dist_list.at(i));
            ret.emplace_back(1.0*distance(sorted_list.begin(),it)/sorted_list.size());
        }

cout<<"sdfasd"<<endl;
        return ret;




    }


    static ARRANGEMENT get_base_arrangement(int index_cost,int tsLength){
        //计算base points
        int segmentSize=index_cost;
        int avgLegnth = tsLength / segmentSize;
        auto points2 = vector<short>(segmentSize);
        for (int i = 0; i < points2.size(); i++) {
            points2[i] = (short) ((i + 1) * avgLegnth);
        }

        points2[points2.size() - 1] = (short) tsLength;

        //转换成ARRANG
        ARRANGEMENT base_arr;

        for (int i=0;i<points2.size();i++){
            base_arr.end.emplace_back(points2.at(i)-1);
        }

        base_arr.start.emplace_back(0);
        for(int i=0;i<points2.size()-1;i++){
            base_arr.start.emplace_back(base_arr.end.at(i)+1);
        }

        for (int i=0;i<tsLength;i++){
            base_arr.order.emplace_back(i);
        }

        for(int i=0;i<points2.size();i++){
            base_arr.length.emplace_back(base_arr.end.at(i)-base_arr.start.at(i)+1);
        }
        return base_arr;
    }

    static double rotation_sketch_USING_REDUCED_SIZE_PAM(vector<double> queryTs, vector<vector<double>> data2D, vector<NodeSegmentSketch> originalSketch,vector<short> points_origin) {
        int clusters=1;
        int times=1;
        int index_cost=32;//2+2+1;
        int  shrink_factor=4;
        int sequence_cost_in_bytes=32/shrink_factor ;
        int my_index_cost=index_cost-1;
        bool flag_use_std= false;


        double base_line_dist= CZMUTIUL::minDist2node_BASELINE(queryTs, data2D, index_cost);

        //减去均值
        vector<double> average= PERMU::base_data(data2D);

        for (int i=0;i<points_origin.size();i++){
            double current_avg=(originalSketch.at(i).indicators.at(0)+originalSketch.at(i).indicators.at(1))/2;
            int start_idx=-1;
            if (i==0){
                start_idx=0;
            }
            else{
                start_idx=points_origin.at(i-1);
            }
            for (int j=start_idx;j<points_origin.at(i);j++){
                average.at(j)=current_avg;
            }
        }

        auto new_data_set=data2D;
        for (int i=0;i<new_data_set.size();i++){
            new_data_set.at(i)=PERMU::minus__(new_data_set.at(i),average);
        }

        //计算最好的arrangement
        vector<ARRANGEMENT> ARR_set=vector<ARRANGEMENT>();

        ARRANGEMENT base_arr=get_base_arrangement( index_cost, queryTs.size());

        vector<double> obj_base=vector<double>();
        for (int i=0;i<new_data_set.size();i++){
            double obj=ARRA::Obj_unsorted(new_data_set.at(i),base_arr);
            obj_base.emplace_back(obj);
        }
        sort(obj_base.begin(), obj_base.end());
        //cout<<obj_base.size()<<endl;
        double obj_threashold=obj_base.at(data2D.size()/10*5);


        //只能为每个 序列单独计算
        double min_dist=DOUBLE_MAX_VALUE;
        int min_dist_idx=-1;
        double min_dist_obj=0;
        double my_min_tlb=0;
        double base_min_tlb=0;
        for (int cont=0;cont<data2D.size();cont++){

            //cout<<cont<<endl;
            auto ts=new_data_set.at(cont);
            vector<double>short_ts;  shrink(ts,short_ts,shrink_factor);
            auto best_arrangement_short=ARRA::get_arrangement_GREEDY_DEEP_OPT_FIX(short_ts,my_index_cost);
            auto best_arrangement= expend(best_arrangement_short,shrink_factor);
            auto arr_8segs=best_arrangement;
            auto arr_4segs=best_arrangement;
            auto arr_2segs=best_arrangement;

            shuffle_variable_by_importance(arr_4segs,4);
            shuffle_variable_by_importance(arr_2segs,2);

            double obj0=ARRA::Obj_unsorted(new_data_set.at(cont), arr_8segs);
            double obj1= ARRA::Obj_unsorted(new_data_set.at(cont),arr_4segs);
            double obj=ARRA::Obj_unsorted(new_data_set.at(cont),arr_2segs);
            double obj2= ARRA::Obj_unsorted(new_data_set.at(cont),base_arr);

            //double obj3= ARRA::Obj_unsorted(data2D.at(cont),base_arr);
            get_new_dev_points_greedy(arr_2segs, my_index_cost);

            auto even_arr_2_short=ARRA::get_arrangement_GREEDY_EVEN(short_ts,  2,my_index_cost);
            auto even_arr_2= expend(even_arr_2_short,shrink_factor);
            shuffle_variable_by_importance(even_arr_2,2);
            get_new_dev_points_EVEN(even_arr_2, my_index_cost);

            best_arrangement=arr_2segs;
            best_arrangement=even_arr_2;
                double objlll=ARRA::Obj_unsorted(new_data_set.at(cont),arr_2segs);
            double objeven2=ARRA::Obj_unsorted(new_data_set.at(cont),even_arr_2);

            auto even_arr_4_short=ARRA::get_arrangement_GREEDY_EVEN(short_ts,  4,my_index_cost);
            auto even_arr_4= expend(even_arr_4_short,shrink_factor);
            shuffle_variable_by_importance(even_arr_4,4);
            get_new_dev_points_EVEN(even_arr_4, my_index_cost);
            double objeven4=ARRA::Obj_unsorted(new_data_set.at(cont),even_arr_4);
            best_arrangement=even_arr_4;
            best_arrangement=base_arr;



            vector<short>  points= vector<short> (); // node 里面只包括每个segment的 end 部分！！！！
            for (int i=0;i<best_arrangement.end.size();i++){
                points.emplace_back(best_arrangement.end.at(i)+1);
            }

            //处理query
            vector<double> adjested_query= PERMU::minus__(queryTs,average);
            auto newadjested_query=vector<double>();
            PERMU::set_by_order_T(adjested_query,newadjested_query, best_arrangement.order);

            //处理data
            auto A_new=data2D.at(cont);
            A_new= PERMU::minus__(A_new,average);
            auto A_ordered=vector<double>();
            PERMU::set_by_order_T(A_new,A_ordered, best_arrangement.order);

            vector<double> avg;  CalcUtil::avgBySegments(newadjested_query, points,avg);
            vector<double> base_line_avg; CalcUtil::avgBySegments(queryTs, points,base_line_avg);
            vector<double> base_ts_avg; CalcUtil::avgBySegments(data2D.at(cont), points,base_ts_avg);
            vector<double> ts_avg; CalcUtil::avgBySegments(A_ordered, points,ts_avg);

            vector<double> std; CalcUtil::devBySegments(newadjested_query,points,std);
            vector<double>ts_std; CalcUtil::devBySegments(A_ordered, points,ts_std);

            double max_std=*max_element(ts_std.begin(),ts_std.end());
            double avg_std=0;
            for (int i=0;i<ts_std.size();i++){
                avg_std+=ts_std.at(i)*best_arrangement.length.at(i);

            }
            avg_std/=data2D.at(0).size();

            double avg_query_std=0;
            for (int i=0;i<ts_std.size();i++){
                avg_query_std+=std.at(i)*best_arrangement.length.at(i);

            }
            avg_query_std/=data2D.at(0).size();

            double  test1=data2D.at(0).size()*pow(avg_query_std-avg_std,2);
            //double test=0;

            double sum = 0;
            for (int i = 0; i < avg.size(); i++) {

                double tempDist = 0;
                double tempDist2=0;
                auto diff=ts_avg.at(i)-avg.at(i);
                tempDist += diff*diff;

                int seglength;
                if (i == 0)
                    seglength= points[i];
                else
                    seglength= points[i] - points[i - 1];
                sum += tempDist * seglength;

            }
            if (flag_use_std) sum+=test1;


            double  my_obj= ARRA::Obj_unsorted(new_data_set.at(cont),best_arrangement);
            sum_totalOBJ_func+=my_obj;
            double objbase= ARRA::Obj_unsorted(new_data_set.at(cont),base_arr);
            sum_baseline_obj+=objbase;



            if ((!flag_use_std) &&(objbase>obj_threashold)) {
                imporved_dist_count++;
                sum+=test1;
            }
            sum = sqrt(sum);

            double  real_dist=DistUtil::euclideanDist(queryTs,data2D.at(cont));

            vector<vector<double>>tmp=vector<vector<double>>();
            tmp.emplace_back(data2D.at(cont));
            double base_line_one_to_one= CZMUTIUL::minDist2node_BASELINE(queryTs, tmp, index_cost);
            double sum_copy=sum;
            sum_tigntness_baseline+=base_line_one_to_one/real_dist;
            sum_tightness_propsed+=sum/real_dist;
            sum_dist_2+=sum*sum;
            sum_base_dist_2+=base_line_one_to_one*base_line_one_to_one;
            sum_real_dist_2+=real_dist*real_dist;
            dist_count++;

            if (sum>real_dist||base_line_one_to_one>real_dist){
                cout<<"FUKD DIST"<<endl;
                exit(4);
            }



            if (min_dist>sum){
                min_dist_idx=cont;
                min_dist=sum;
                min_dist_obj=my_obj;
                my_min_tlb=sum/real_dist;
                base_min_tlb=base_line_one_to_one/real_dist;
            }


        }


        current_cnt++;
        sum_min_obj+=min_dist_obj;
        sum_my_min_tlb+=my_min_tlb;
        sum_base_min_tlb+=base_min_tlb;
        return min_dist;
    }


    static void shrink(vector<double>& o_data,vector<double>& n_data,int factor){
        n_data=vector<double>(o_data.size()/factor,0);
        int size=o_data.size();
        for(int i=0;i<size/factor;i++){

            for (int j=0;j<factor;j++){
                n_data.at(i)+=o_data.at(i*factor+j);
            }

        }
        return;
    }

    //恢复 arrangement的
    static ARRANGEMENT expend(ARRANGEMENT& A, int factor){
        ARRANGEMENT ret=A;
        int size=ret.start.size();
        for (int i=0;i<size;i++){
            ret.start.at(i)*=factor;
            ret.end.at(i)=ret.end.at(i)*factor+factor-1;
            ret.length.at(i)*=factor;
        }
        for (int i=0;i<ret.devpoints_insequence.size();i++){
            ret.devpoints_insequence.at(i)=ret.devpoints_insequence.at(i)*factor+factor-1;
        }



        vector<int> new_order=vector<int>(factor*ret.order.size());
        size=new_order.size();
        for (int i=0;i<size;i++){
            new_order.at(i)=ret.order.at(i/factor)*factor+i%factor;
        }
        ret.order=new_order;
        return ret;
    }

    static void shufuule(ARRANGEMENT& A, int ranged_segments){
        int size=A.order.size();
        int seg_length=size/ranged_segments;
        auto tmp=A.order;
        for (int i=0;i<ranged_segments;i++){

            sort(tmp.begin(),tmp.begin()+i*seg_length);
        }
        A.order=tmp;

    }


    //假设能欧整除
    static void shuffle_variable_length_idx(ARRANGEMENT &A, vector<int> points_idx){
        int previous_start=0;
        auto tmp=A.order;
        for(int i=0;i<points_idx.size();i++){
            int end=A.end.at(points_idx.at(i));
            sort(tmp.begin()+previous_start,tmp.begin()+end+1);
            previous_start=end+1;
        }
        A.order=tmp;
    }

    static void get_new_dev_points_greedy(ARRANGEMENT &A, int cnt_dummy_segments){
        A.start.clear();
        A.end.clear();
        A.length.clear();
        A.start.emplace_back(0);
        A.end.emplace_back(A.order.size()-1);
        A.length.emplace_back(A.order.size());

        auto tmp_points_to_insert= A.devpoints_insequence;
        A.devpoints_insequence.clear();

        for (auto dev_point:tmp_points_to_insert){
            A= ARRA::add_dev_point( dev_point, A);
        }

        int count=cnt_dummy_segments-A.devpoints_insequence.size()-1;
        if (count<0){
            cout<<"not enough budget"<<endl;
            exit(4);
        }

        insert_segments(A,count);

    }

    static void get_new_dev_points_EVEN(ARRANGEMENT &A, int cnt_dummy_segments){
        A.start.clear();
        A.end.clear();
        A.length.clear();
        A.start.emplace_back(0);
        A.end.emplace_back(A.order.size()-1);
        A.length.emplace_back(A.order.size());


        A.devpoints_insequence.clear();



        int avg_seg_length=A.order.size()/cnt_dummy_segments;
        for (int i=1; i<cnt_dummy_segments;i++){
            A= ARRA::add_dev_point( i*avg_seg_length-1, A);
        }


    }

    static void insert_segments(ARRANGEMENT & A,int cont_points){

        for (int i=0;i<cont_points;i++){

            //find
            int max_length_idx=-1;
            int max_length=-1;
            for (int idx=0;idx<A.length.size();idx++){
                if (max_length<A.length.at(idx)){
                    max_length=A.length.at(idx);
                    max_length_idx=idx;
                }
            }

            //insert
            int dev_point=(A.end.at(max_length_idx)+A.start.at(max_length_idx))/2;
            A=ARRA::add_dev_point(dev_point,A);


        }
    }

    static void shuffle_variable_by_importance(ARRANGEMENT &A,int max_segments){
        int previous_start=0;
        auto tmp=A.order;
        if (max_segments<=1){
            cout<<"Wrong max segs"<<endl;
            exit(4);
        }
       auto pos=A.devpoints_insequence;
        pos.resize(max_segments-1);
        A.devpoints_insequence=pos; sort(A.devpoints_insequence.begin(),A.devpoints_insequence.end());// 直接将不需要的划分点抛弃了
        pos.emplace_back(A.end.at(A.end.size()-1));
        sort(pos.begin(),pos.end());
        for(int i=0;i<pos.size();i++){
            int end=pos.at(i);
            sort(tmp.begin()+previous_start,tmp.begin()+end+1);
            previous_start=end+1;
        }
        A.order=tmp;
    }

    //一个递归调用函数
    static void split(vector<vector<double>>& TSS, int start,int end, vector<short> & rets);



    static double test_succeed_by_using_tree_minDist2node(vector<double>& queryTs, vector<vector<double>>& data2D , vector<short>& nodeSplitPoints, MYNode* node);

    static vector<NodeSegmentSketch> new_sketch_after_peaking(vector<vector<double>>& data2D, vector<short>& nodeSplitPoints);


    static void analyse(vector<vector<double>> mean2D);


    static void analyse_and_transform(vector<vector<double>> mean2D,vector<vector<double>>& new_data2D,vector<double> query,vector<double> & new_query);

    static vector<NodeSegmentSketch> new_sketch_after_adjust_for_mean(vector<vector<double>>& data2D, vector<short>& nodeSplitPoints);

};

double CZMUTIUL::test_succeed_by_using_tree_minDist2node(vector<double>& queryTs, vector<vector<double>>& data2D, vector<short>& nodeSplitPoints, MYNode* node) {
    double sum_diff_std = 0;
    double sum_avg=0;
    //auto average=base_data<double>(data2D);
    auto average=vector<double>(256,0);



    auto avg_std_list=vector<double>();
    vector<NodeSegmentSketch> nodeSegmentSketches=vector<NodeSegmentSketch>(nodeSplitPoints.size());
    for (int i=0;i<data2D.size();i++){
        vector<double>series=data2D.at(i);

        vector<double>shifted_series= PERMU::minus__(series,average);
        double avg_std=0;
        for (int j = 0; j < nodeSplitPoints.size(); j++) {
            int fromIdx=MYNode::getSegmentStart(nodeSplitPoints, j);
            int toIdx=MYNode::getSegmentEnd(nodeSplitPoints, j);
            SeriesSegmentSketch seriesSegmentSketch = Mean_StdSketcher::doSketch(shifted_series, fromIdx, toIdx);

            nodeSegmentSketches.at(j).indicators[0] = max2(nodeSegmentSketches.at(j).indicators[0], seriesSegmentSketch.mean);
            nodeSegmentSketches.at(j).indicators[1] = min2(nodeSegmentSketches.at(j).indicators[1], seriesSegmentSketch.mean);
            nodeSegmentSketches.at(j).indicators[2] = max2(nodeSegmentSketches.at(j).indicators[2], seriesSegmentSketch.std);
            nodeSegmentSketches.at(j).indicators[3] = min2(nodeSegmentSketches.at(j).indicators[3], seriesSegmentSketch.std);
            avg_std+=seriesSegmentSketch.std*(toIdx-fromIdx);
        }
        avg_std/=data2D.at(0).size();
        avg_std_list.emplace_back(avg_std);
    }

    sort(avg_std_list.begin(),avg_std_list.end());

    vector<short> points = nodeSplitPoints;
    vector<double> adjested_query= PERMU::minus__(queryTs,average);
    vector<double> avg;  CalcUtil::avgBySegments(adjested_query, points,avg);
    vector<double> stdDev;  CalcUtil::devBySegments(adjested_query, points,stdDev);

    double avg_query_std=0;
    for (int i=0;i<stdDev.size();i++){
        int fromIdx=MYNode::getSegmentStart(nodeSplitPoints, i);
        int toIdx=MYNode::getSegmentEnd(nodeSplitPoints, i);
        avg_query_std+=stdDev.at(i)*(toIdx-fromIdx);
    }
    avg_query_std/=data2D.at(0).size();

    for (int i = 0; i < avg.size(); i++) {
        double tempDist = 0;
        if ((stdDev[i] - nodeSegmentSketches[i].indicators[2]) * (stdDev[i] - nodeSegmentSketches[i].indicators[3]) > 0) {
            auto diff=min2(abs(stdDev[i] - nodeSegmentSketches[i].indicators[2]), abs(stdDev[i] - nodeSegmentSketches[i].indicators[3]));
            tempDist += diff*diff;
        }

        double tempDist2=0;
        if ((avg[i] - nodeSegmentSketches[i].indicators[0]) * (avg[i] - nodeSegmentSketches[i].indicators[1]) > 0) {
            auto  diff=min2(abs(avg[i] - nodeSegmentSketches[i].indicators[0]), abs(avg[i] - nodeSegmentSketches[i].indicators[1]));
            tempDist2 += diff*diff;
        }

        //计算序列长度
        int seglength;
        if (i == 0)
            seglength= nodeSplitPoints[i];
        else
            seglength= nodeSplitPoints[i] - nodeSplitPoints[i - 1];

        sum_diff_std += tempDist * seglength;
        sum_avg+= tempDist2 * seglength;
    }

    double sum3=0;
    double min_avg_std=avg_std_list.at(0);
    double max_avg_std=avg_std_list.at(avg_std_list.size()-1);
    if ((min_avg_std-avg_query_std)*(max_avg_std-avg_query_std)>0){
        double diff=min2(abs(min_avg_std-avg_query_std),abs(max_avg_std-avg_query_std));
        sum3=queryTs.size()*diff*diff;
    }

    if (sum_diff_std>sum3){
        sum3=sum_diff_std;
    }
    double sum= sum3 + sum_avg;
    sum = sqrt(sum);

    /*
    if (node->getFileName()=="D:/DST_EXP/INDEX/256RandomWalkNORM/21_mean_(96,112,0.4460)_L_11_34659"){
        cout<<"dajfldsfjgl;djflgjdfslkjg*********"<<endl;
    }
     */

    double new_sum_22=0;


    advanced_tree* tree_root= advanced_tree::build_tree(node, 0,true);


    for (int i=0;i<data2D.size();i++){
        vector<double>shifted_series= PERMU::minus__(data2D.at(i),average);
        double real_dist=DistUtil::euclideanDist(adjested_query,shifted_series);
        advanced_tree::update_sketch_mean(shifted_series, tree_root);
        advanced_tree::update_sketch_std(shifted_series,tree_root);
    }
    double sum2_m=tree_root->min_dist2_node_mean(tree_root,adjested_query);
    vector<double> stdQ;  CalcUtil::devBySegments(queryTs, tree_root->split_point, stdQ);
    double sum2_s=tree_root->min_dist2_node_std_linear(tree_root,adjested_query,tree_root->split_point,stdQ);

    if (sum_diff_std>sum2_s){
        sum2_s=sum_diff_std;
    }

    double new_sum=sqrt(sum2_m+sum2_s);




    if(false){
        if (new_sum_22>new_sum||(sum_avg>sum2_m*1.0001 && sum2_m>=0.001)||(sum3>sum2_s*1.0001 && sum2_s>0.001)){
            cout<<"the plane gose wrong"<<endl;
            exit(4);
        }
    }




    advanced_tree::destroy(tree_root);
    if (new_sum>sum) {
        sum = new_sum;
    }
    else if(sum>new_sum*1.0001) {
        if(false){
            pride_count++;
            cout<<"that should not happen"<<new_sum<< " "<<sum<<endl;
            exit(4);
        }

    }

    return sum;
};



vector<NodeSegmentSketch> CZMUTIUL::new_sketch_after_peaking(vector<vector<double>>& data2D, vector<short>& nodeSplitPoints){

    //计算每个element 的均值
    vector<double> averages=PERMU::base_data<double>(data2D);


    //修正之后的均值和方差的值
    vector<NodeSegmentSketch> ret=vector<NodeSegmentSketch>(nodeSplitPoints.size());
    vector<vector<double>> mu_list=vector<vector<double>>(data2D.size(),vector<double>(nodeSplitPoints.size()));
    vector<vector<double>> sigma_list=vector<vector<double>>(data2D.size(),vector<double>(nodeSplitPoints.size()));
    for (int i=0;i<data2D.size();i++){
        //每条序列
        vector<double>series=data2D.at(i);
        vector<double>shifted_series= PERMU::minus__(series,averages);



        for (int j = 0; j < nodeSplitPoints.size(); j++) {
            int fromIdx=MYNode::getSegmentStart(nodeSplitPoints, j);
            int toIdx=MYNode::getSegmentEnd(nodeSplitPoints, j);
            SeriesSegmentSketch seriesSegmentSketch = Mean_StdSketcher::doSketch(shifted_series, fromIdx, toIdx);

            mu_list.at(i).at(j)=seriesSegmentSketch.mean;
            sigma_list.at(i).at(j)=seriesSegmentSketch.std;



            if (ret.at(j).indicators.empty()) //not initial
            {
                ret.at(j).indicators = vector<indicator_type>(4);                //float    todo
                ret.at(j).indicators[0] = DOUBLE_MAX_VALUE * -1; //for max mean
                ret.at(j).indicators[1] = DOUBLE_MAX_VALUE; //for min mean
                ret.at(j).indicators[2] = DOUBLE_MAX_VALUE * -1; //for max stdev
                ret.at(j).indicators[3] = DOUBLE_MAX_VALUE; //for min stdev
            }

            ret.at(j).indicators[0] = max2(ret.at(j).indicators[0], seriesSegmentSketch.mean);
            ret.at(j).indicators[1] = min2(ret.at(j).indicators[1], seriesSegmentSketch.mean);
            ret.at(j).indicators[2] = max2(ret.at(j).indicators[2], seriesSegmentSketch.std);
            ret.at(j).indicators[3] = min2(ret.at(j).indicators[3], seriesSegmentSketch.std);
        }
    }
    analyse(mu_list);

    return  ret;
}



void CZMUTIUL::analyse(vector<vector<double>> mean2D){
    vector<double>diff=vector<double>(mean2D.at(0).size());
    for (int dem=0;dem<mean2D.at(0).size();dem++){
        vector<double>data=vector<double>(mean2D.size());

        for (int j=0;j<mean2D.size();j++){
            data.at(j)=mean2D.at(j).at(dem);
        }


        sort(data.begin(),data.end());
        diff.at(dem)=abs(data.at(0)-data.at(data.size()-1));
        cout<<dem<<endl;
    }

    vector<int> diff_order=ORDER_FUNCS::get_order_T_F(diff);
    vector<double> ordered_diff=vector<double>(diff_order.size());
    PERMU::set_by_order_T_F(diff,ordered_diff,diff_order);
    cout<<"debug"<<endl;


    return;
}


void CZMUTIUL::analyse_and_transform(vector<vector<double>> mean2D,vector<vector<double>>& new_data2D,vector<double> query,vector<double> & new_query){
    vector<double>diff=vector<double>(mean2D.at(0).size());
    for (int dem=0;dem<mean2D.at(0).size();dem++){
        vector<double>data=vector<double>(mean2D.size());

        for (int j=0;j<mean2D.size();j++){
            data.at(j)=mean2D.at(j).at(dem);
        }


        sort(data.begin(),data.end());
        diff.at(dem)=abs(data.at(0)-data.at(data.size()-1));
    }

    vector<int> diff_order=ORDER_FUNCS::get_order_T_F(diff);
    vector<double> ordered_diff=vector<double>(diff_order.size());
    //set_by_order_T_F(diff,ordered_diff,diff_order);
    new_data2D=vector<vector<double>>(mean2D.size());

    for (int i=0;i<mean2D.size();i++){
        vector<double> tmp=vector<double>(diff_order.size());
        PERMU::set_by_order_T_F(mean2D.at(i),tmp,diff_order);
        new_data2D.at(i)=tmp;
    }

    new_query=vector<double>(diff_order.size());

    PERMU::set_by_order_T_F(query,new_query,diff_order);

    cout<<"debug"<<endl;


    return;
}

//一个递归调用函数
void CZMUTIUL::split(vector<vector<double>>& TSS, int start,int end, vector<short> & rets){ //todo 可以优化

    if (end-start<10){
        return;
    }
    vector<double> sum_left=vector<double>(TSS.size(),0);
    vector<double> sum_right=vector<double>(TSS.size(),0);
    vector<double> sum_square_left=vector<double>(TSS.size(),0);
    vector<double> sum_square_right=vector<double>(TSS.size(),0);


    for (int id=0;id<TSS.size();id++){
        for (int i=start;i<end;i++){
            sum_right.at(id)+=TSS.at(id).at(i);
            sum_square_right.at(id)+=TSS.at(id).at(i)*TSS.at(id).at(i);
        }
    }

    vector<double> original_sum=sum_right;
    vector<double> original_square_sum=sum_square_right;


    int l_left=0,l_right=end- start;

    double origin_min_sum= *min_element(original_sum.begin(),original_sum.end());
    double origin_max_sum=*max_element(original_sum.begin(),original_sum.end());
    double origin_score=pow((origin_max_sum-origin_min_sum),2)/(end-start);


    vector<double> original_std=vector<double>(TSS.size());
    for (int id=0;id<TSS.size();id++){
        original_std.at(id)=(original_square_sum.at(id)/(end-start))-pow(original_sum.at(id)/(end-start),2);
    }

    double origin_max_std=*max_element(original_std.begin(),original_std.end());
    double origin_min_std=*min_element(original_std.begin(),original_std.end());
//origin_score+=pow(origin_max_std-origin_min_std,2)*(end-start);


    double  sum_score=DOUBLE_MAX_VALUE;
    int id_____=-1;

    for (int i=start;i<end-1;i++){ //最后一步，如果不是end-1的话，l_right=0了就
        l_left++;
        l_right--;
        vector<double> std_left=vector<double>(TSS.size());
        vector<double> std_right=vector<double>(TSS.size());

        for (int id=0;id<TSS.size();id++){

            sum_left.at(id)+=TSS.at(id).at(i);
            sum_right.at(id)-=TSS.at(id).at(i);
            sum_square_left.at(id)+=TSS.at(id).at(i)*TSS.at(id).at(i);
            sum_square_right.at(id)-=TSS.at(id).at(i)*TSS.at(id).at(i);
            double average_=original_sum.at(id)/(end-start);
            double l_average= sum_left.at(id)/l_left;
            double r_average=sum_right.at(id)/l_right;
            std_left.at(id)=sum_square_left.at(id)/ l_left-l_average*l_average;
            std_right.at(id)=sum_square_right.at(id)/l_right-r_average*r_average;
        }





        double min_sum_left=* min_element(sum_left.begin(),sum_left.end());
        double max_sum_left=* max_element(sum_left.begin(),sum_left.end());
        double min_sum_right=*min_element(sum_right.begin(),sum_right.end());
        double max_sum_right=*max_element(sum_right.begin(),sum_right.end());
        double  score1=pow((max_sum_left-min_sum_left),2)/l_left;
        double  score2=pow((max_sum_right-min_sum_right),2)/l_right;


        double min_std_left=*min_element(std_left.begin(),std_left.end());
        double max_std_left=*max_element(std_left.begin(),std_left.end());
        double min_std_right=*min_element(std_right.begin(),std_right.end());
        double max_std_right=*max_element(std_right.begin(),std_right.end());

        double  score3=pow((min_std_left-max_std_left),2)*l_left;
        double  score4=pow((min_std_right-max_std_right),2)*l_right;

        double dist_improve=0;




        if (sum_score>score1+score2){
            sum_score=score1+score2;
            id_____=i;
        }

    }
    if(origin_score*0.5>sum_score){ //说明效果更好了

        rets.emplace_back(id_____+1);
        cout<<id_____+1<<endl;
        split(TSS,start,id_____+1,rets);
        split(TSS,id_____+1,end,rets);
    }
}


vector<NodeSegmentSketch> CZMUTIUL::new_sketch_after_adjust_for_mean(vector<vector<double>>& data2D, vector<short>& nodeSplitPoints){

    vector<double> averages=PERMU::base_data<double>(data2D);
    vector<NodeSegmentSketch> ret=vector<NodeSegmentSketch>(nodeSplitPoints.size());
    for (int i=0;i<data2D.size();i++){
        //每条序列
        vector<double>series=data2D.at(i);
        vector<double>shifted_series= PERMU::minus__(series,averages);
        for (int j = 0; j < nodeSplitPoints.size(); j++) {
            int fromIdx=MYNode::getSegmentStart(nodeSplitPoints, j);
            int toIdx=MYNode::getSegmentEnd(nodeSplitPoints, j);
            SeriesSegmentSketch seriesSegmentSketch = Mean_StdSketcher::doSketch(shifted_series, fromIdx, toIdx);

            if (ret.at(j).indicators.empty()) //not initial
            {
                ret.at(j).indicators = vector<indicator_type>(4);
                ret.at(j).indicators[0] = DOUBLE_MAX_VALUE * -1; //for max mean
                ret.at(j).indicators[1] = DOUBLE_MAX_VALUE; //for min mean
                ret.at(j).indicators[2] = DOUBLE_MAX_VALUE * -1; //for max stdev
                ret.at(j).indicators[3] = DOUBLE_MAX_VALUE; //for min stdev
            }

            ret.at(j).indicators[0] = max2(ret.at(j).indicators[0], seriesSegmentSketch.mean);
            ret.at(j).indicators[1] = min2(ret.at(j).indicators[1], seriesSegmentSketch.mean);
            ret.at(j).indicators[2] = max2(ret.at(j).indicators[2], seriesSegmentSketch.std);
            ret.at(j).indicators[3] = min2(ret.at(j).indicators[3], seriesSegmentSketch.std);
        }
    }
    return  ret;
}




#endif //MAIN_CPP_CZMUTLI_H
