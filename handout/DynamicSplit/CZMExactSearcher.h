//
// Created by admin on 2022/9/10.
//

#include "../globals.h"
#include "./MYNode.h"
#include "../Util/TimeSeriesAndDistUtil.h"
#include "./DistTools.h"
#include "./CZMUTLI.h"
#include "SAXBuffer.h"
#include "TREE_HEAD.h"


#ifndef MAIN_CPP_CZMINDEXEXACTSEARCHER_H
#define MAIN_CPP_CZMINDEXEXACTSEARCHER_H



/**
 * Created by IntelliJ IDEA.
 * User: ZhuShengqi
 * Date: 11-7-18
 * Time: 下午10:18
 * To change this template use File | Settings | File Templates.
 */

//MY_BASIC_FILE GOODLog=MY_BASIC_FILE("./GOODlog.txt");
//MY_BASIC_FILE BADLog=MY_BASIC_FILE("./BADlog.txt");

class CZMExactSearcher {
public:
    static int query_ID;
    static int calcDistCount;
    static int leafCount;
    static int sax_node_count;
    static My_timer searchTotalTime;
    static My_timer searchIOTime;
    static My_timer searchApproTime;

    //classic exactFile
    static void mainexec(vector<string> args) {


        SAXBufferManager::getInstance()->setBuffereSize(BUFFER_MEM);


        string searchFileName;
        if (args.size() >= 1){
            searchFileName = args[0];
        }
        cout << "searchFileName = " + searchFileName << endl;
        string indexPath = "";


        if (args.size() >= 2){
            indexPath = args[1];
        }
        cout << "indexPath = " + indexPath << endl;

        search_in_batch(searchFileName, indexPath);

    }

    //启发式地找到查询点所在的块
    static MYNode *findNearestNode(vector<double> &queryTs, MYNode *currentNode) {
        if (currentNode->isTerminal()) {
            return currentNode;
        } else //internal node
        {
            if (currentNode->splitPolicy.routeToLeft(queryTs))
                return findNearestNode(queryTs, currentNode->left);
            else
                return findNearestNode(queryTs, currentNode->right);
        }
    }

    static void add_random_ness(vector<double> &ts){

        for (int i=0;i<ts.size();i++){
            double r=1.0*rand()/RAND_MAX-0.5;
            ts.at(i)+=r;
        }
        CZMUTIUL::normalize(ts);
    }

    static void search_in_batch(string searchFileName, string indexPath) {
        string resultFileString = indexPath + ".search_in_batch.log.txt";

        calcDistCount = 0;
        leafCount = 0;

        MY_BASIC_FILE pw = MY_BASIC_FILE(resultFileString);
        pw.open_ascii_append();

        if (indexPath.at(indexPath.length()-1)!=File_Separator){
            indexPath+=File_Separator;
        }
        string indexFileName = indexPath  + "treeRoot.index.bin";
        pw.println("indexFileName = " + indexFileName);

searchTotalTime.resume(); //加载node 节点的时间
searchIOTime.resume();
        MY_BASIC_FILE indexFile=MY_BASIC_FILE(indexFileName);
        MYNode* newRoot_real;
        if (indexFile.exists()) {
            cout << "reading idx fileName..." + indexFileName << endl;
            pw.println("reading idx fileName..." + indexFileName);
            newRoot_real = MYNode::loadFromBinary(indexFileName, indexPath);
        } else {
            cout << "indexPath not exists! " + indexPath << endl;
            pw.println("indexPath not exists! " + indexPath);
            return;
        }
searchIOTime.suspend();
searchTotalTime.suspend(); //

        int totalTsCount = newRoot_real->getSize();
        int tsLength = global_ts_length;
        cout << "tsLength:" + to_string(tsLength) << " threshold:" + to_string(newRoot_real->threshold)<<" totalTsCount:" + to_string(totalTsCount) <<  endl;
        pw.println("tsLength:" + to_string(tsLength)+ " threshold:" + to_string(newRoot_real->threshold)+" totalTsCount:" + to_string(totalTsCount));


        pw.println("---------------Exact search_in_batch-----------------" + F::Date());

        int queryCount = global_query_count;
        cout << "queryCount = " + to_string(queryCount) << endl;    pw.println("queryCount = " + to_string(queryCount));
        vector<double> leafCounts = vector<double>(queryCount); // 各个节点访问叶节点数量
        vector<double> proneRatios = vector<double>(queryCount); //各个节点的purn ratio
        vector<double> sax_node_cont=vector<double>(queryCount);

        BinaryTimeSeriesReader timeSeriesReader = BinaryTimeSeriesReader(searchFileName, global_query_count, tsLength);
        timeSeriesReader.open();
        int c = 0;

        while (timeSeriesReader.hasNext()&& timeSeriesReader.ts_read <= global_query_count) {
            c++;

            cout <<F::Date()+ "************   " + to_string(c) << "   ******************"<< endl;
            pw.println("************   " + to_string(c) + "   ******************" + F::Date());
            vector<double> queryTs = timeSeriesReader.next();
            add_random_ness(queryTs);
            double  mu,std;
            calculate_mu_std(&queryTs[0],0,queryTs.size(),&mu,&std);
            //cout<<"mu: "<<mu<<" std: "<<std<<endl;

            //if (c<99) continue;
searchTotalTime.resume(); //只计量这个函数的时间
            MYNode *result_node = exactSearchTree(queryTs, newRoot_real);
searchTotalTime.suspend();
            cout << "result_node.level = " + to_string(result_node->level) << endl;
            cout << "result_node.current_node_size = " + to_string(result_node->current_node_size) << endl;
            sax_node_cont.at(c-1)=sax_node_count;
            leafCounts[c - 1] = leafCount;
            proneRatios[c - 1] = (1 - calcDistCount * 1.0 / totalTsCount); //不需要被读取和计算距离的节点数量

            cout << "leafCount = " + to_string(leafCount);  cout<<"  sax_node_access:"<<sax_node_cont.at(c-1)<<endl;         pw.println("leafCount = " + to_string(leafCount));
            cout << "calcDistCount = " + to_string(calcDistCount) << endl;  pw.println("calcDistCount = " + to_string(calcDistCount));
            cout << "proneRatios[c-1] = " << proneRatios[c - 1] << endl;    pw.println("proneRatios[c-1] = " + to_string(proneRatios[c - 1]));
        }
        timeSeriesReader.close();

        searchTotalTime.suspend();
        searchIOTime.suspend();
        searchApproTime.suspend();

        cout << "*********** statistics for exact search_in_batch **********" << endl;
        cout<<"check sum"<<CalcUtil::avg(tree_min_dist)<<"  cout: "<<tree_min_dist.size()<<endl;

        pw.println("avg(leafCounts) = " + to_string(CalcUtil::avg(leafCounts)));
        cout << "avg(leafCounts) = " << to_string(CalcUtil::avg(leafCounts)) << endl;
        pw.println("avg(proneRatios) = " + to_string(CalcUtil::avg(proneRatios)));
        cout << "avg(proneRatios) = " + to_string(CalcUtil::avg(proneRatios)) << endl;
        pw.println("ExactSearch TotalTime = " + to_string(searchTotalTime.getTime()) + "s");
        cout << "ExactSearch TotalTime = " << searchTotalTime.getTime()  << "s" << endl;
        pw.println("ExactSearch ApproximateSearchTime = " + to_string(searchApproTime.getTime()) + "s");
        cout << "ExactSearch ApproximateSearchTime = " << searchApproTime.getTime()  << "s" << endl;
        pw.println("ExactSearch IOTime = " + to_string(searchIOTime.getTime() ) + "s");
        cout << "ExactSearch IOTime = " << searchIOTime.getTime() << "s" << endl;
        double locationTime = (searchTotalTime.getTime() - searchIOTime.getTime()) ;
        pw.println("ExactSearch LocationTime = " + to_string(locationTime) + "s");
        cout << "ExactSearch CPU time = " << locationTime << "s" << endl;

        cout<<"totoal sax accessed:"<< SAXBufferManager::getInstance()->ioRead<<endl;

        cout<<"tightness:"<<sum_tightness_propsed/dist_count<<"\t baseline:"<<sum_tigntness_baseline/dist_count<<"  "<<dist_count<<endl;
        cout<<"my_avg_obj"<<sum_totalOBJ_func/dist_count<<"\t base line obj:"<<sum_baseline_obj/dist_count<<endl;
        cout<<"sum_dist_2:"<<sum_dist_2<<"\t base_dist_2:"<<sum_base_dist_2<<endl;
        cout<<"sum _real_dist_2"<<sum_real_dist_2<<endl;
        int  total_count=CalcUtil::avg(leafCounts)*leafCounts.size()+global_advnaced_tree_purn_count+global_sax_purn_count;
        cout << "total_count:" << total_count << "\tpurn_count:" << global_advnaced_tree_purn_count << "\t purned ratio:" << 1.0 * global_advnaced_tree_purn_count / total_count << "base line ratio:" << 1.0 * global_sax_purn_count / total_count <<"sax count"<<global_sax_purn_count<< "\twe are better::" << 1.0 * we_are_better_count / total_count << endl;
       cout<<"my final cont: "<<global_my_final_count<<" left: "<<CalcUtil::avg(leafCounts)*leafCounts.size()-global_my_final_count <<endl;
       cout<<"base line count: "<<global_base_purn_count<<" left: "<<CalcUtil::avg(leafCounts)*leafCounts.size()-global_base_purn_count <<endl;
        cout<<"mind_dist_obj:"<<sum_min_obj/total_count<<endl;
        cout << "minDist_TLB:" << sum_my_min_tlb / total_count << "\tbase tlb:"<< sum_base_min_tlb/total_count<<endl;
        cout << "improved ratio:" << 1.0 * imporved_dist_count / dist_count << endl;
        cout<<"purning levels:"<<endl;
        cout<<"pride_coutnt:"<<pride_count<<endl;
        cout<<"total byte used:"<<byte_used<<endl;
        cout<<"t80 "<<t_80<<" f80 "<<f_80<<endl;
        cout<<"t90 "<<t_90<<" f90 "<<f_90<<endl;
        cout<<"t_other "<<t_less<<" f_other "<<f_less<<endl;

        pw.safe_close();
        SAXBufferManager:: getInstance()->ReleaseAllMemory();
        MYNode::release_memory(newRoot_real);
    }

    static double minDist2_node_sax(MYNode* node, vector<double>& queryTs) {

        vector<sax_type> sax;
searchIOTime.resume();
        node->get_sax_from_node(sax);                    //找到sax 文件并且读出sax表示
searchIOTime.suspend();

        vector<short> points = global_sax_points;  //找到sax 划分点

        vector<double> avg;  CalcUtil::avgBySegments(queryTs, points,avg);
       // vector<double> stdDev;  CalcUtil::devBySegments(queryTs, points,stdDev);

        vector<int> length;
        for (int i=0;i<avg.size();i++){
            if (i == 0)
                length.emplace_back( points[i]);
            else
                length.emplace_back(points[i] - points[i - 1]);
        }


        int seg_size= avg.size();
        double  min_dist2=DOUBLE_MAX_VALUE;
        int ts_count_max= sax.size() / global_sax_length; //有多少条数据
        int ts_count=node->current_node_size;
        for (int i=0; i < ts_count; i++){
            double sum = 0;

            for (int j = 0; j < seg_size; j++) {

                //cout<<ts_avg.at(j)<<"   "<<avg.at(j)<<endl;

                double tempDist = SAX::minidist2_double_to_isax(avg[j], sax.at(i * global_sax_length + j));
                sum += tempDist * length[j];
            }
            if (min_dist2 > sum){
                min_dist2=sum;
            }
        }


        return sqrt(min_dist2);
    }




    static int minDist2_node_sax_test(MYNode* node,vector<int>& length,vector<double>& avg,vector<double>& stdDev,double bsf2) {

        vector<sax_type> sax;
        int need_to_improve_points=0;

        node->get_sax_from_node(sax);

        int seg_size= avg.size();
        double  min_dist2=DOUBLE_MAX_VALUE;
        int ts_count=node->current_node_size;

        min_dist2=DOUBLE_MAX_VALUE;
        auto short_points = global_short_sax_points;
        auto points=global_sax_points;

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
                avg_std+= stdDev[j] * (toIdx - fromIdx);
            }
            avg_std/=(to-from);
            stdQ_short.emplace_back(avg_std);
        }



        for (int i=0; i < ts_count; i++){
            double sum = 0;
            for (int j = 0; j < seg_size; j++) {
                double tempDist = SAX::minidist2_double_to_isax(avg[j], sax.at(i * global_sax_length + j));
                sum += tempDist * length[j];
            }


            if (node->current_node_size<=global_max_save_count){
                for (int j = 0; j < global_short_sax_length; j++) {
                    double tempDist = SAX::minidist2_double_to_isax(stdQ_short[j], sax.at(global_ts_cont_per_node_threashold*global_sax_length-(i+1) * global_short_sax_length + j));
                    sum += tempDist * MYNode::getSegmentLength(short_points,j);
                }
            } else{
                int cnt_more=node->current_node_size-global_max_save_count;
                int cnt_effective=global_max_save_count-global_sax_length/global_short_sax_length*cnt_more;
                if(i<cnt_effective){
                    for (int j = 0; j < global_short_sax_length; j++) {
                        double tempDist = SAX::minidist2_double_to_isax(stdQ_short[j], sax.at(global_ts_cont_per_node_threashold*global_sax_length-(i+1) * global_short_sax_length + j));
                        sum += tempDist * MYNode::getSegmentLength(short_points,j);
                    }
                }

            }

            if (bsf2 > sum){
                need_to_improve_points++;
            }
        }

        return need_to_improve_points;
    }



    static double minDist2_node_sax_my(MYNode* node,vector<double>& Q) {

        vector<sax_type> sax;
        searchIOTime.resume();
        node->get_sax_from_node(sax);
        searchIOTime.suspend();

        double  min_dist2=DOUBLE_MAX_VALUE;
        int ts_count_max= sax.size() / global_sax_length;
        int ts_count=node->current_node_size;
        //ts_count= sax.size() / global_sax_length;


        vector<double> average=vector<double>(node->sax_mean.size());
        SAX::approximate_value_from_SAX_mybase(node->sax_mean,average);
        auto tsQ= minus__(Q,average);
        vector<double> stdQ_short; vector<int> length_short;
        vector<double> avgQ; vector<int> length;
        F::get_mu_short_std_list_according_to_idx(node->current_arrangemnt, tsQ, avgQ,  stdQ_short,  length,length_short );

        int sax_max_length_in_byte=global_ts_cont_per_node_threashold*global_sax_length;

        for (int i=0; i < ts_count; i++){
            double sum = 0;
            for (int j = 0; j < global_sax_length; j++) {
                //auto s=sax.at(i * global_sax_length + j);
               // if (s==255||s==0){
                   // cout<<"over the max"<<endl;
                //}
                double tempDist = SAX::minidist2_double_to_isax(avgQ[j], sax.at(i * global_sax_length + j));
                sum += tempDist * length[j];
            }
            vector<unsigned  char> ss;
            //强化下界函数


            if (ts_count<=global_max_save_count){
                for (int j = 0; j < global_short_sax_length; j++) {


                    double tempDist = SAX::minidist2_double_to_isax(stdQ_short[j], sax.at(sax_max_length_in_byte-(i+1) * global_short_sax_length + j));
                    sum += tempDist * length_short[j];
                }
            } else{
                int local_short_sax_length=1;
                int space_left=global_ts_cont_per_node_threashold-node->current_node_size;
                int cnt_effective=space_left*global_sax_length/local_short_sax_length;
                if(i<cnt_effective){
                    double std_short_short=0;
                    std_short_short += stdQ_short[0]*length_short[0];
                    std_short_short += stdQ_short[1]*length_short[1];
                    std_short_short += stdQ_short[2]*length_short[2];
                    std_short_short += stdQ_short[3]*length_short[3];
                    std_short_short/=global_ts_length;

                    for (int j = 0; j < local_short_sax_length; j++) {
                        double tempDist = SAX::minidist2_double_to_isax(std_short_short, sax.at(sax_max_length_in_byte-(i+1) * local_short_sax_length + j));
                        sum += tempDist * global_ts_length;
                    }
                }
            }

            if (min_dist2 > sum){
                min_dist2=sum;
            }
        }




        return sqrt(min_dist2);
    }


    static double minDist2_node_sax(MYNode* node,vector<int>& length,vector<double>& avg,vector<double>& stdDev) {

        vector<sax_type> sax;
        searchIOTime.resume();
        node->get_sax_from_node(sax);                    //找到sax 文件并且读出sax表示
        searchIOTime.suspend();

        int seg_size= avg.size();
        double  min_dist2=DOUBLE_MAX_VALUE;
        int ts_count_max= sax.size() / global_sax_length;
        int ts_count=node->current_node_size;


        min_dist2=DOUBLE_MAX_VALUE;
        auto short_points = global_short_sax_points;
        auto points=global_sax_points;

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
                avg_std+= stdDev[j] * (toIdx - fromIdx);
            }
            avg_std/=(to-from);
            stdQ_short.emplace_back(avg_std);
        }



        for (int i=0; i < ts_count; i++){
            double sum = 0;
            for (int j = 0; j < seg_size; j++) {
                double tempDist = SAX::minidist2_double_to_isax(avg[j], sax.at(i * global_sax_length + j));
                sum += tempDist * length[j];
            }


            if(false){
                if (node->current_node_size<=global_max_save_count){
                    for (int j = 0; j < global_short_sax_length; j++) {
                        double tempDist = SAX::minidist2_double_to_isax(stdQ_short[j], sax.at(global_ts_cont_per_node_threashold*global_sax_length-(i+1) * global_short_sax_length + j));
                        sum += tempDist * MYNode::getSegmentLength(short_points,j);
                    }
                } else{
                    int cnt_more=node->current_node_size-global_max_save_count;
                    int cnt_effective=global_max_save_count-global_sax_length/global_short_sax_length*cnt_more;
                    if(i<cnt_effective){
                        for (int j = 0; j < global_short_sax_length; j++) {
                            double tempDist = SAX::minidist2_double_to_isax(stdQ_short[j], sax.at(global_ts_cont_per_node_threashold*global_sax_length-(i+1) * global_short_sax_length + j));
                            sum += tempDist * MYNode::getSegmentLength(short_points,j);
                        }
                    }
                }
            }





            if (min_dist2 > sum){
                min_dist2=sum;
            }
        }




        return sqrt(min_dist2);
    }



    static int minDist2_node_sax(MYNode* node,vector<int>& length,vector<double>& avg,vector<double>& stdDev,double  bsf,vector<double> stdQ_short) {
        vector<sax_type> sax;
        searchIOTime.resume();
        node->get_sax_from_node(sax);
        searchIOTime.suspend();

        double bsf2=bsf*bsf;
        int seg_size= avg.size();
        int ts_count_max= sax.size() / global_sax_length;
        int ts_count=node->current_node_size;
        for (int i=0; i < ts_count; i++){
            double sum = 0;
            for (int j = 0; j < seg_size; j++) {
                double tempDist = SAX::minidist2_double_to_isax(avg[j], sax.at(i * global_sax_length + j));
                sum += tempDist * length[j];
            }
            if ( sum<= bsf2){
                double sum2=0;
                if (node->current_node_size<=global_max_save_count){
                    for (int j = 0; j < global_short_sax_length; j++) {
                        double tempDist = SAX::minidist2_double_to_isax(stdQ_short[j], sax.at(global_ts_cont_per_node_threashold*global_sax_length-(i+1) * global_short_sax_length + j));
                        sum2 += tempDist * MYNode::getSegmentLength(global_short_sax_points,j);
                    }
                }

                else{
                    int cnt_more=node->current_node_size-global_max_save_count;
                    int cnt_effective=global_max_save_count-global_sax_length/global_short_sax_length*cnt_more;
                    if(i<cnt_effective){
                        for (int j = 0; j < global_short_sax_length; j++) {
                            double tempDist = SAX::minidist2_double_to_isax(stdQ_short[j], sax.at(global_ts_cont_per_node_threashold*global_sax_length-(i+1) * global_short_sax_length + j));
                            sum2 += tempDist * MYNode::getSegmentLength(global_short_sax_points,j);
                        }
                    }

                }

                if (sum+sum2<=bsf2){
                    return i;
                }

            }
        }
        return -1;
    }



    static MYNode *exactSearchTree(vector<double> &queryTs, MYNode *root) {
        int query_count=0;
        int query_win_count=0;
        int query_lose_count=0;
        int query_tie_count=0;
        int local_purn_count=0;
        int local_purn_count_my=0;
        int local_advanced_tree_count=0;

        bool print_infor= false;
        bool print_detail_for_each_query= false;

        leafCount = 0;
        calcDistCount = 0;
        sax_node_count=0;

searchApproTime.resume();
        MYNode *approxNode = findNearestNode(queryTs, root);

        PqItem bsfAnswer = PqItem();


searchIOTime.resume();
        vector<vector<double>> tss; TimeSeriesFileUtil::readSeriesFromBinaryFileAtOnce(approxNode->getFileName(),queryTs.size(),tss);
searchIOTime.suspend();

        //访问最近的节点
        bsfAnswer.node = approxNode;
        bsfAnswer.dist = DistUtil::minDist_series(tss, queryTs);
searchApproTime.suspend();
        leafCount++;
        calcDistCount += bsfAnswer.node->getSize();
        cout << "approxbsf.node = " + bsfAnswer.node->getFileName()  << "\t approxbsf.dist = " << bsfAnswer.dist << endl;
        //bsfAnswer.dist=6;
        cout<<"set the bsf to: "<<bsfAnswer.dist<<endl;

        //使用优先队列，由根节点向下搜索
        priority_queue<PqItem, vector<PqItem>, DistComparator> pq;

        PqItem tempItem = PqItem();
        tempItem.node = root;
        tempItem.dist = DistTools::minDist2node(root, queryTs);
        pq.push(tempItem);


        vector<short> points = global_sax_points;  //找到sax 划分点
        vector<double> avgQ;  CalcUtil::avgBySegments(queryTs, points, avgQ);
        vector<double> stdQ;  CalcUtil::devBySegments(queryTs, points, stdQ);

        vector<int> segLengthQ;
        for (int i=0; i < avgQ.size(); i++){
            if (i == 0)
                segLengthQ.emplace_back(points[i]);
            else
                segLengthQ.emplace_back(points[i] - points[i - 1]);
        }


        auto short_points = global_short_sax_points;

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


        //优先队列玩法
        PqItem minPqItem;
        while (!pq.empty()) {
            minPqItem = pq.top();
            pq.pop();



            int pos_start_to_go=0;
            if (minPqItem.dist >= bsfAnswer.dist) break; //这个dist 是根据index计算出来的 todo recover
            if (minPqItem.node->isTerminal()) { //叶子节点，只能直接计算了
            double my_dist=0;

                if (true){


                    if (true){
                        //double sax_dist= minDist2_node_sax(minPqItem.node,segLengthQ, avgQ, stdQ);
                        //double sax_dist= minDist2_node_sax(minPqItem.node,  queryTs);


                        double sax_dist;

                        if(flag_my_method)   sax_dist=minDist2_node_sax_my(minPqItem.node,  queryTs);
                        else sax_dist= minDist2_node_sax(minPqItem.node,  queryTs);
                        if (false){


                        }
                        if (sax_dist>=bsfAnswer.dist) {
                            global_sax_purn_count++;
                            continue;
                        }

                        my_dist=sax_dist;

                    }

                    if(false){
                        pos_start_to_go=minDist2_node_sax(minPqItem.node,segLengthQ, avgQ, stdQ,bsfAnswer.dist,stdQ_short);
                        if (pos_start_to_go==-1){
                            global_sax_purn_count++;
                            SAXBuffer* saxBuffer=SAXBufferManager::getInstance()->getSAXBuffer(minPqItem.node->sax_parient->getFileName()+".sax");
                            saxBuffer->succeed_count++;
                            //continue; //通过索引直接过滤了
                        }

                    }
                }

                leafCount++;
                calcDistCount += minPqItem.node->getSize();


                //磁盘读
searchIOTime.resume();
                string fileName = minPqItem.node->getFileName();
                vector<vector<double>> tss; TimeSeriesFileUtil::readSeriesFromBinaryFileAtOnce(fileName,queryTs.size(),tss);


/*################*/
                double old_dist=minPqItem.dist;
/*################*/


searchIOTime.suspend();

                //CPU 计算
                minPqItem.dist = DistUtil::minDist_series(tss, queryTs,pos_start_to_go);
                if (my_dist>minPqItem.dist){
                    cout<<"wrong dist"<<endl;
                    exit(4);
                }

                if (query_count<0) {
                    if(print_infor) cout<<endl;
                    double real_dist = minPqItem.dist;

                    double advanced_dist = minPqItem.node->minDist2_node_advanced_tree(queryTs);
                    double sax_dist = 0;
                    query_count++;

                    double min_base_line = DOUBLE_MAX_VALUE;
                    double min_my_final = DOUBLE_MAX_VALUE;
                    double min_std=DOUBLE_MAX_VALUE;
                    double min_p1=DOUBLE_MAX_VALUE;

                    int base_seg = 16;
                    bool flag_set_mean = true;
                    bool flag_use_new_tss_set = false;


                    TREE_HEAD::clear_all();
                    TREE_HEAD::ts_length=global_ts_length;
                    auto arrs = ARRA::get_several_segment(TREE_HEAD::ts_length, base_seg);
                    int idx_base = TREE_HEAD::regi(arrs.at(0));




                    auto queryTs_tmp = queryTs;
                    vector<double> average=vector<double>(minPqItem.node->sax_mean.size());
                    SAX::approximate_value_from_SAX_mybase(minPqItem.node->sax_mean,average);
                    for (int i = 0; i < tss.size(); i++) {
                        tss.at(i) = PERMU::minus__(tss.at(i), average);
                    }
                    queryTs_tmp= PERMU::minus__(queryTs,average);
                    auto arr=minPqItem.node->current_arrangemnt;





                    auto arrs2 = ARRA::get_several_segment(TREE_HEAD::ts_length,
                                                                      base_seg + 1); //增加一个segment的结果
                    int idx_p1 = TREE_HEAD::regi(arrs2.at(0));

                    vector<vector<double>> new_tss = vector<vector<double>>();
                    if (flag_use_new_tss_set) {
                        for (auto ts: tss) {
                            if (TREE_HEAD::OBJ_noramlize(idx_p1, ts) > -1) {
                                new_tss.emplace_back(ts);
                            }
                        }
                        tss = new_tss;
                    } else {
                        new_tss = tss;
                    }


                    int idx_new = -1;
                    if (new_tss.size() > 0) {
                        auto arra = arrs.at(0);
                         //idx_new=TREE_HEAD::regi(arra);
                        if (false) auto lll = ARRA::l_batch_swap_imp__(tss, arra, base_seg, 10, 1.001);
                        idx_new = TREE_HEAD::regi(arr);
                        if (print_detail_for_each_query) {
                            cout << "tss size " << new_tss.size() << endl;
                            for (int i = 0; i < arra.length.size(); i++) {
                                cout << arra.length.at(i) << " ";
                            }
                        }
                        double _sum_obj_befor = 0;
                        double _sum_obj_after = 0;

                        for (int i = 0; i < new_tss.size(); i++) {
                            _sum_obj_befor += TREE_HEAD::OBJ_noramlize(idx_base, new_tss.at(i));//base seg obj
                            _sum_obj_after += TREE_HEAD::OBJ_noramlize(idx_new, new_tss.at(i)); // transed base seg obj
                        }
                        if (print_infor) cout << "average obj: " << _sum_obj_befor / new_tss.size() << " -> "
                             << _sum_obj_after / new_tss.size() << endl;

                    } else {
                        cout << "new tss size is 0" << endl;
                        TREE_HEAD::regi(arrs.at(0));
                        continue;
                    }





                    vector<double> base_obj_list;
                    vector<double> real_dist_list;
                    vector<double> base_dist_list;
                    vector<double> new_dist_list;
                    vector<double> query_base_obj;


                    double query_obj = TREE_HEAD::OBJ_noramlize(idx_base, queryTs_tmp);
                    if (print_infor) cout << "query_obj,base,new,p1: " << TREE_HEAD::OBJ_noramlize(idx_base, queryTs_tmp) << " -> " << TREE_HEAD::OBJ_noramlize(idx_new, queryTs_tmp)
                         << " <- " << TREE_HEAD::OBJ_noramlize(idx_p1, queryTs_tmp) << endl;


                    double sum_tlb_new=0;
                    double sum_tlb_base=0;;
                    double sum_tlb_p1=0;
                    double sum_tlb_std=0;
                    double sum_tlb_imp=0;

                    //TREE_HEAD::print_arrangement(idx_new);

                    for (int i = 0; i < tss.size(); i++) {
                        double real = DistUtil::euclideanDist(queryTs_tmp, tss[i]);
                        double base_obj = TREE_HEAD::OBJ_noramlize(idx_base, tss.at(i));
                        auto tmp = vector<vector<double>>();
                        tmp.emplace_back(tss.at(i));


                        double base_dist = TREE_HEAD::new_dist(tss.at(i), queryTs_tmp, idx_base, false);
                        double base_p1=TREE_HEAD::new_dist(tss.at(i), queryTs_tmp, idx_p1, false);


                        double imp_base = TREE_HEAD::new_dist(tss.at(i), queryTs_tmp, idx_new, false);
                        if (query_ID==58&&i==2){
                           // cout<<endl;
                        }
                        double imp_std = TREE_HEAD::new_dist(tss.at(i), queryTs_tmp, idx_new, true);

                        if (real<0.0001) {
                            continue;
                        }
                        if (imp_std > real){
                            cout<<"wrong new lb"<<endl;
                            exit(4);
                        }


                        sum_tlb_base+=base_dist / real;;
                        sum_tlb_std+= imp_std / real;
                        sum_tlb_imp+=imp_base/real;
                        sum_tlb_p1+= base_p1 / real;


                        base_obj_list.emplace_back(base_obj);    //
                        base_dist_list.emplace_back(base_dist); //
                        real_dist_list.emplace_back(real);       //
                        new_dist_list.emplace_back(imp_base);
                        query_base_obj.emplace_back(query_obj);


                        if (min_base_line > base_dist) {
                            min_base_line = base_dist;
                        }
                        if (min_my_final > imp_base) {
                            min_my_final = imp_base;
                        }
                        if (min_std > imp_std) {
                            min_std = imp_std;
                        }
                        if (min_p1 > base_p1) {
                            min_p1 = base_p1;
                        }

                        //cout<<"d"<<endl;
                    }



                    new_dist_list.clear();
                    query_base_obj.clear();
                    base_obj_list.clear();
                    base_dist_list.clear();
                    real_dist_list.clear();

                    if (min_std > real_dist) {
                        cout<<"my_finaly is not so correct"<<endl;
                        exit(4);
                    }
                    if (min_std >= bsfAnswer.dist) {
                       // cout<<min_std-my_dist<<endl;
                        if (tss.size()<=800){
                            cout<<"a case ";                            cout<<min_std-my_dist<<" ";
                        }
                       if (min_std-my_dist>0.1){
                          // cout<<tss.size() << "  "<<min_std-my_dist<<" ";
                       }
                        global_my_final_count++;
                        local_purn_count_my++;
                        //通过索引直接过滤了
                    }

                    if (min_base_line > bsfAnswer.dist) {
                        global_base_purn_count++;
                        local_purn_count++;
                    }


                    if (print_infor){
                         cout << "\tbase: " << sum_tlb_base / (tss.size()) << " \timp: " << sum_tlb_imp / (tss.size()) << "\tdiff: " << (sum_tlb_imp - sum_tlb_base) / (tss.size()) << " min_dist_new " << min_my_final << " old_min_dist: " << min_base_line << endl;
                        cout << "\t\t \t" << " p1:" << sum_tlb_p1 / (tss.size() ) << "\t std:" << sum_tlb_std / (tss.size() )  << endl;
                    }

                    if (print_infor) cout << "query ID:\t" << to_string(query_ID++) << " size: "<<tss.size()  << " diff: " << min_my_final - min_base_line << endl;
                    if (min_my_final > min_base_line * 1.0001) {
                        query_win_count++;
                        if (print_detail_for_each_query) cout << "win" << " " << min_my_final - min_base_line << endl;
                    } else if (min_my_final * 1.0001 < min_base_line) {
                        query_lose_count++;
                        if (print_detail_for_each_query) cout << "lose" << endl;
                    } else {
                        query_tie_count++;
                        if (print_detail_for_each_query)cout << "tie" << endl;
                    }





                    // int need_to_improve_cnt=minDist2_node_sax_test(minPqItem.node,segLengthQ, avgQ, stdQ,bsfAnswer.dist*bsfAnswer.dist);
                    // cout<<"old:"<<  old_dist<<"\tnew_dist:"<<sax_dist<<"\treal_dist:"<<real_dist <<"\tbsf:"<< bsfAnswer.dist<<" need to improve cnt: "<<need_to_improve_cnt<<" node size:"<<minPqItem.node->current_node_size<< " pos_start: "<<pos_start_to_go<<" "<<endl;
                    if (sax_dist > real_dist) {
                        cout << "sax is not so correct" << endl;
                        exit(4);
                    }
                    if (advanced_dist > real_dist) {
                        cout << "tree is not so correct" << endl;
                        exit(4);
                    }
                    if (sax_dist >= bsfAnswer.dist) {
                        global_sax_purn_count++;
                    }
                    if (advanced_dist >= bsfAnswer.dist) {

                    }

                    if (print_detail_for_each_query)
                        cout << "min_dist:" << min_base_line << "\tmy_final_dist:" << min_my_final << endl;
                    if (print_detail_for_each_query)
                        cout << "old:" << old_dist << "\tnew_dist:" << sax_dist << "\treal_dist:" << real_dist
                             << "\tbsf:" << bsfAnswer.dist << " node size:" << minPqItem.node->current_node_size
                             << " pos_start: " << pos_start_to_go << " " << endl;
                    if (print_detail_for_each_query)cout << endl;
                }



                if (false){

                if(false){
                    cout<<"at"<<minPqItem.node->getFileName()<<endl;


                      double new_dist1=0;





                    double base_line_dist_sax=0;
                    double ttt= minDist2_node_sax(minPqItem.node,  queryTs);
                    base_line_dist_sax=ttt;
                    PAM_BETTER_COUNT=0;


                    double base_line_dist= CZMUTIUL::minDist2node_BASELINE(queryTs, tss, global_sax_length);
                    base_line_dist_sax= CZMUTIUL::minDist2node_BASELINE_SAX(queryTs, tss, global_sax_length);
                    if (base_line_dist_sax>base_line_dist){
                        cout<<"wrong baseline"<<endl;
                    }
                    //base_line_dist_sax=base_line_dist;


                    if (abs(base_line_dist_sax-ttt)>=0.0001*base_line_dist_sax){
                        cout<<base_line_dist_sax<<"  " << ttt<<endl;
                        cout<<"sax is not so correct"<<endl;
                        exit(4);
                    }


//double pam_dist2=new_dist0;
double pam_dist2=new_dist1;



                    node_count.at(minPqItem.node->nodeSplitPoints.size())++;
                    if (pam_dist2>bsfAnswer.dist){
                        cout<<"good"<<endl;
                        node_puring_count.at(minPqItem.node->nodeSplitPoints.size())++;
                        global_advnaced_tree_purn_count++;
                    } else{
                        cout<<"bad"<<endl;
                    }

                    if (base_line_dist_sax>bsfAnswer.dist){
                        global_sax_purn_count++;
                    }
                    if (pam_dist2>base_line_dist_sax){
                        we_are_better_count++;
                    }
                        /*
                    double new_dist=pam_dist2;
                    if (pam_dist2>base_line_dist*1.001){
                        cout<<"win"<<endl;
                    }
                    else{cout<<"lose"<<endl;}*/

                    cout<<"old:"<<  old_dist<<"\tnew_dist:"<<pam_dist2<<"\tbase line:"<<base_line_dist_sax<<"\tPAM dist: "<<pam_dist2<<"\treal_dist:"<< minPqItem.dist<<"\tbsf:"<< bsfAnswer.dist<<endl;
                    cout<<endl;
                    if ( minPqItem.dist<pam_dist2){
                        cout<<"wrong lb"<<endl;
                        exit(4);
                    }

                    //old_dist=base_line_dist;

                    /*
                    if(old_dist*1.001<new_dist){
                        cout<<"HAPPY FUCKER:"<<new_dist-old_dist<<endl;
                        cout<<"old:"<<  old_dist<<"\tnew_dist:"<<new_dist<<"\tbase line:"<<base_line_dist<<"\tPAM dist: "<<pam_dist2<<"\treal_dist:"<< minPqItem.dist<<"\tbsf:"<< bsfAnswer.dist<<endl;
                        cout<<"at"<<minPqItem.node->getFileName()<<endl;
                        if(new_dist>bsfAnswer.dist){
                            cout<<"GOOD NEWS"<<endl;
                            GOODLog.write("GOOD NEWS");
                            // exit(22);
                        }


                        if (minPqItem.dist<new_dist) {
                            cerr<<"wrong LB"<<endl;
                            exit(4);
                        }
                        cout<<"DEBUG"<<endl;
                        string str1="old:"+ to_string(old_dist)+ "\tnew_dist:"+ to_string(new_dist)+"\treal_dist:"+
                                    to_string(minPqItem.dist)+"\tbsf:"+ to_string(bsfAnswer.dist)+to_string(new_dist-old_dist)+"\t"+"\n";
                        GOODLog.write(str1);

                        string str2="at"+ minPqItem.node->getFileName()+"\n";
                        GOODLog.write(str2);



                    }
                    if(new_dist*1.001<old_dist){
                        cout<<"SAD FUCKER:"<<new_dist-old_dist<<endl;
                        cout<<"old:"<<  old_dist<<"\tnew_dist:"<<new_dist<<"\treal_dist:"<< minPqItem.dist<<"\tbsf:"<< bsfAnswer.dist<<endl;
                        cout<<minPqItem.node->getFileName()<<endl;
                        cout<<"DEBUG"<<endl;

                        string str1="old:"+ to_string(old_dist)+ "\tnew_dist:"+ to_string(new_dist)+"\treal_dist:"+
                                    to_string(minPqItem.dist)+"\tbsf:"+ to_string(bsfAnswer.dist)+to_string(new_dist-old_dist)+"\t""\n";
                        BADLog.write(str1);

                        string str2="at"+ minPqItem.node->getFileName()+"\n";
                        BADLog.write(str2);


                    }
                     */}
                }


                //EuclideanCounter += minPqItem.node.amount;
                if (bsfAnswer.dist >= minPqItem.dist) {
                    bsfAnswer.dist = minPqItem.dist;
                    bsfAnswer.node = minPqItem.node;
                }
            } else {     //minPqItem 是中间结点
                //for left
                tempItem = PqItem();
                tempItem.node = minPqItem.node->left;
                tempItem.dist = DistTools::minDist2node(tempItem.node, queryTs);

                if (tempItem.dist < bsfAnswer.dist){
                    pq.push(tempItem);
                }

                //for right
                tempItem = PqItem();
                tempItem.node = minPqItem.node->right;
                tempItem.dist = DistTools::minDist2node(tempItem.node, queryTs);

                if (tempItem.dist < bsfAnswer.dist){
                    pq.push(tempItem);
                }
            }
        }
        sax_node_count= SAXBufferManager:: getInstance()->ioRead;

        cout<<"prun my tree: "<<local_advanced_tree_count<<endl;
        cout<<"porn base: "<<local_purn_count<<" left: "<<query_count-local_purn_count << " purn my: "<<local_purn_count_my<<" left: "<<query_count-local_purn_count_my<<endl;
        cout<<"query win count: "<<query_win_count<<"  query lose count:"<<query_lose_count<<" total: "<<query_count<<endl;
        cout<<"average_dist_cont:"<<average_rank/current_cnt<<endl;
        cout << "exact  node = " + bsfAnswer.node->getFileName()  << "\t\texact dist = " << bsfAnswer.dist<< endl;
        tree_min_dist.emplace_back(bsfAnswer.dist );
        cout << "calcDistCount = " + to_string(calcDistCount) << "\ttotoal time = " << searchTotalTime.getTime() << endl;


        //SAXBufferManager:: getInstance()->ReleaseAllMemory();
        return bsfAnswer.node;
    }
};
int CZMExactSearcher::query_ID=0;
int    CZMExactSearcher::calcDistCount=0;
int    CZMExactSearcher::leafCount=0;
int  CZMExactSearcher::sax_node_count=0;
My_timer CZMExactSearcher::searchIOTime=My_timer(); //搜索时候=读取内存节点的时间+读取叶子节点的时间 = 加载node节点时间+ exactSearchTree 加载序列的时间
My_timer CZMExactSearcher::searchTotalTime=My_timer(); //读取内存节点的时间+每个query的时间之和    = 加载node节点时间 +  exactSearchTree函数每次执行的时间之和
My_timer CZMExactSearcher::searchApproTime=My_timer(); //仅包含近似求解的时间 =exactSearchTree：：findNearestNode+  该节点io+求解时间


#endif //MAIN_CPP_CZMINDEXEXACTSEARCHER_H
