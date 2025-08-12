//
// Created by admin on 2022/9/10. 
//

#ifndef MAIN_CPP_MYNODE_H
#define MAIN_CPP_MYNODE_H

/*
#include <SAXUtil.h>
#include <TightnessTestor.h>
 */
#include "../globals.h"
#include "../Util/CalcUtil.h"
#include "./SplitPolicy.h"
#include "./IRange.h"
#include "./Sketch.h"
#include "./TreeInfo.h"
#include "./FileBuffer.h"
#include "SAXBuffer.h"
#include "PERMUTATION.h"
#include "SAXUtil.h"
#include "ARRA.h"





class advanced_tree;

/**
 * Created by IntelliJ IDEA.
 * User: wangyang
 * Date: 11-4-27
 * Time: 下午9:07
 * To change this template use File | Settings | File Templates.
 */
class MYNode{
public:
    int threshold=0;//节点数据大小
    int current_node_size = 0; //以该节点为根的子树中序列大小
    int level = 0; //start from 0
    int ID=0;
    int base_set_size=0; //记录set base 时候的大小，如果太小的话，就重新来
    bool isLeft= false;



    string indexPath; //todo 应该是 static ，但是就是不好使
    string bufferFileName="";

    vector<short> nodeSplitPoints;  //      真正记载划分点的序列
    vector<short> hsNodePoints;     //      只需记载潜在划分点

    MYNode* parent= nullptr,* left= nullptr,* right= nullptr;//


    vector<sax_type> sax_mean;
    vector<vector<bool>> current_arrangemnt;

    MYNode* sax_parient=nullptr;
    bool is_sax_parient= false;
    short sax_pos_idx=-1; //sax文件中的相对位置
    vector<MYNode*> l_leaves;
    vector<MYNode*> r_leaves;

    int leave_count_sax=0; //实际上不完全是叶节点的数量，当没有叶子节点的时候，这个值是1

    advanced_tree* tree_root=nullptr;


    vector<NodeSegmentSketch> nodeSegmentSketches;
    vector<NodeSegmentSketch> hsNodeSegmentSketches;//transient 为了增加分段，虽然源代码拒绝序列化，但是实际上有必要存储，否则就成为了静态数据结构
    SplitPolicy splitPolicy; //


    MYNode()= default; //这是个特殊的方式，仅用于序列化，不会真正意义上产生新的节点

    explicit MYNode(MYNode* parent) {//分裂创造新节点，此时不需要添加sax相关信息，因为分裂的时候会处理
        this->parent = parent;
        level = parent->level + 1;
        this->indexPath = parent->indexPath;
        this->threshold = parent->threshold;
        this->ID=GlobalNodeID; GlobalNodeID++;
        //MYNode(parent->indexPath, parent->threshold); //在JAVA中真的可以这样做，但是c++ 不行
        //C++ 中不能在构造函数中调用构造函数！！！C++ 中不能在构造函数中调用构造函数！！！C++ 中不能在构造函数中调用构造函数！！！

        //构造advan tree

    }


    advanced_tree* bulid_advanced_tree(int segments);

    void update_advanced_tree_info(vector<double>&ts);



    MYNode(string indexPath, int threshold) {  //初始化创造新节点
        this->indexPath = indexPath;
        this->threshold = threshold;
        this->ID=GlobalNodeID; GlobalNodeID++;

        //添加sax相关信息
        this->is_sax_parient=true;
        this->sax_parient=this;
        this->sax_pos_idx=this->sax_parient->leave_count_sax;
        SAXBufferManager* saxBufferManager=SAXBufferManager:: getInstance();
        SAXBuffer* saxBuffer= saxBufferManager->getSAXBuffer(this->getFileName()+".sax");
        saxBuffer->newbufferedList.emplace_back(vector<sax_type >(global_ts_cont_per_node_threashold * global_sax_length));
        this->sax_parient->leave_count_sax++;


        //原始节点就不需要了构造advan tree
        //tree_root=  bulid_advanced_tree(0);
    }

    //MYNode(){}

    void get_sax_from_node(vector<sax_type>& sax){
        if (this->sax_parient==nullptr){
            cout<<"contains no sax_file!"<<endl;
            exit(4);
        }
        string file_name=this->sax_parient->getFileName()+".sax";
        SAXBufferManager* saxBufferManager=SAXBufferManager:: getInstance();
        SAXBuffer* saxBuffer= saxBufferManager->getSAXBuffer(file_name);
        if (saxBuffer->newbufferedList.empty()){
            saxBuffer->load_all_sax_list_at_once_query_only(this->sax_parient->leave_count_sax);
        }
        sax=saxBuffer->newbufferedList.at(this->sax_pos_idx);
        saxBuffer->accessed_count++;
        return;

    }


    //-1 ,在左边
    //0，正好是自己
    //1，在右边
    int in_left_sub_tree(MYNode* sub_node){
        if (sub_node==this){
            return 0;
        }
        auto current=sub_node;
        while (current ->parent!= this){
            current=current->parent;
        }
        //current 已经是当前的子树了
        if (current==this->left){
            return -1;
        }
        else if(current==this->right){
            return  1;
        } else{

        }
        cout<<"cannot find the direction oif this co"<<endl;
        exit(4);
    }


    void get_all_sax_list_from_sax_node(vector<vector<sax_type>>& sax_lists_of_nodes){
        if (!this->is_sax_parient){
            cout<<"this is not a sax_parient"<<endl;
        }
        string fileName=this->getFileName()+".sax";
        SAXBufferManager* saxBufferManager=SAXBufferManager::getInstance();
        SAXBuffer* saxBuffer= saxBufferManager->getSAXBuffer(fileName);
        saxBuffer->get_all_by_meargeing(sax_lists_of_nodes);
        return;
    }

    static void readSeriesFromBinaryFileAtOnce(string fileName, int tsLength,vector<vector<double>>& ret)  { //throws IOException double[][] readSeriesFromBinaryFileAtOnce(string fileName, int tsLength)
        MY_BASIC_FILE file=MY_BASIC_FILE(fileName);
        long fileSize = file.file_size_in_Byte();
        int count = (int) (fileSize / global_ts_length / sizeof(ts_type));
        file.open_in();
        ret = vector<vector<double>>(count, vector<double>(tsLength)) ; // double[][] ret = new double[importance][tsLength];
        file.read(ret);
        file.safe_close();
    }



    void leaf_split_sax(MYNode* left, MYNode*right){
        if (this->sax_parient->is_sax_parient== false){
            cout<<"contains no sax_file!"<<endl;
            exit(4);
        }

        MYNode* current_sax_parent=this->sax_parient;
        if (current_sax_parent->leave_count_sax + 1 > global_sax_max_leaf_count){ //split,因为树的性质保证了左边非空则右边非空，所以分裂之后两边最多是leaf_count_threashold -1 个节点

            vector<vector<sax_type>> sax_lists_of_nodes;

            current_sax_parent->get_all_sax_list_from_sax_node(sax_lists_of_nodes);


            current_sax_parent->left->is_sax_parient=true;
            current_sax_parent->left->leave_count_sax=current_sax_parent->l_leaves.size();

            string fileName=current_sax_parent->left->getFileName()+".sax";
            SAXBufferManager* saxBufferManager=SAXBufferManager::getInstance();
            SAXBuffer* left_saxBuffer= saxBufferManager->getSAXBuffer(fileName);


            for (int i=0;i< current_sax_parent->l_leaves.size();i++){
                current_sax_parent->l_leaves.at(i)->sax_parient= current_sax_parent->left;

                //todo 转移数据
                int old_sax_pos_idx=current_sax_parent->l_leaves.at(i)->sax_pos_idx;
                current_sax_parent->l_leaves.at(i)->sax_pos_idx=i;
                left_saxBuffer->newbufferedList.emplace_back(sax_lists_of_nodes.at(old_sax_pos_idx));
                int ret= current_sax_parent->left->in_left_sub_tree(current_sax_parent->l_leaves.at(i));
                if (ret==-1){
                    current_sax_parent->left->l_leaves.emplace_back(current_sax_parent->l_leaves.at(i));
                }
                else if (ret==1){
                    current_sax_parent->left->r_leaves.emplace_back(current_sax_parent->l_leaves.at(i));
                }
            }






            current_sax_parent->right->is_sax_parient=true;
            current_sax_parent->right->leave_count_sax=current_sax_parent->r_leaves.size();

             fileName=current_sax_parent->right->getFileName()+".sax";
            SAXBuffer* right_saxBuffer= saxBufferManager->getSAXBuffer(fileName);


            for (int i=0;i< current_sax_parent->r_leaves.size();i++){
                current_sax_parent->r_leaves.at(i)->sax_parient= current_sax_parent->right;
                int old_sax_pos_idx=current_sax_parent->r_leaves.at(i)->sax_pos_idx;
                current_sax_parent->r_leaves.at(i)->sax_pos_idx=i;
                right_saxBuffer->newbufferedList.emplace_back(sax_lists_of_nodes.at(old_sax_pos_idx));


                int ret= current_sax_parent->right->in_left_sub_tree(current_sax_parent->r_leaves.at(i));
                if (ret==-1){
                    current_sax_parent->right->l_leaves.emplace_back(current_sax_parent->r_leaves.at(i));
                }
                else if (ret==1){
                    current_sax_parent->right->r_leaves.emplace_back(current_sax_parent->r_leaves.at(i));
                }

            }


            //消灭原有的sax节点
            saxBufferManager->DeleteFile(current_sax_parent->getFileName()+".sax");
            current_sax_parent->is_sax_parient= false;
            current_sax_parent->l_leaves.clear();
            current_sax_parent->r_leaves.clear();
            current_sax_parent->leave_count_sax=0;
            current_sax_parent->sax_parient=nullptr;
            current_sax_parent->sax_pos_idx=-1;

            this->leaf_split_sax(left, right); //重新试图插入,此时原节点的sax father已经发生了变化！
        }
        else{ //only append左子树获得父亲的id，右子树重新给一个id

            string fileName=this->sax_parient->getFileName()+".sax";
            SAXBufferManager* saxBufferManager=SAXBufferManager::getInstance();
            SAXBuffer* saxBuffer= saxBufferManager->getSAXBuffer(fileName);
            auto current_sax_parent=this->sax_parient;



            left->sax_parient=this->sax_parient;
            left->sax_pos_idx=this->sax_pos_idx;
            saxBuffer->newbufferedList.at(this->sax_pos_idx)=vector<sax_type >(global_ts_cont_per_node_threashold * global_sax_length, 0);
            int ret= current_sax_parent->in_left_sub_tree(left);
            if (ret==-1){
                current_sax_parent->l_leaves.emplace_back(left);
            }
            else if (ret==1){
                current_sax_parent->r_leaves.emplace_back(left);
            }

            right->sax_parient=this->sax_parient;
            right->sax_pos_idx=this->sax_parient->leave_count_sax;
            current_sax_parent->leave_count_sax++;
            saxBuffer->newbufferedList.emplace_back(vector<sax_type>(global_ts_cont_per_node_threashold * global_sax_length, 0));

            ret= current_sax_parent->in_left_sub_tree(right);
            if (ret==-1){
                current_sax_parent->l_leaves.emplace_back(right);
            }
            else if (ret==1){
                current_sax_parent->r_leaves.emplace_back(right);
            }


            //消灭 this 的信息
            this->sax_parient=nullptr;
            this->sax_pos_idx=-1;
            auto s = find(current_sax_parent->l_leaves.begin(), current_sax_parent->l_leaves.end(), this);
            if (s!= current_sax_parent->l_leaves.end()){
                current_sax_parent->l_leaves.erase(s);
            }

            s = find(current_sax_parent->r_leaves.begin(), current_sax_parent->r_leaves.end(), this);
            if (s!= current_sax_parent->r_leaves.end()){
                current_sax_parent->r_leaves.erase(s);
            }



        }


    }

    void to_non_leaf_node();




    bool isRoot() {
        return parent == nullptr;
    }


    int getSegmentSize() {
        return nodeSplitPoints.size();
    }

    static short getSegmentStart(vector<short>& points, int idx) {
        if (idx == 0)
            return 0;
        else
            return points[idx - 1];
    }

    static short getSegmentEnd(vector<short>& points, int idx) {
        return points[idx];
    }

    int getSegmentLength(int i) {
        if (i == 0)
            return nodeSplitPoints[i];
        else
            return nodeSplitPoints[i] - nodeSplitPoints[i - 1];
    }

    static int getSegmentLength(vector<short>& points, int i) {
        if (i == 0)
            return points[i];
        else
            return points[i] - points[i - 1];
    }


    int getSize() {
        return current_node_size;
    }

    bool isTerminal() {
        return (left == nullptr && right == nullptr);
    }

    //向叶子节点加入序列
    void append_to_buffer(vector<double>& timeSeries){
        // to ts buffer
        FileBufferManager* fileBufferManager = FileBufferManager::getInstance();
        FileBuffer* fileBuffer = fileBufferManager->getFileBuffer(getFileName());
        //fileBuffer->bufferedList.emplace_back(timeSeries);
        fileBuffer->newbufferedList.insert(fileBuffer->newbufferedList.end(),timeSeries.begin(),timeSeries.end());
        fileBuffer->fileBufferManager->addCount(1);
        return;
    }


    //同时也加入sax表示
    void append_to_sax_buffer(vector<double>& timeSeries,vector<short>& points,vector<short>& short_points,int pos,int short_sax_length){ //pos==this->current_node_size,

        SAXBufferManager* saxBufferManager = SAXBufferManager::getInstance();
        SAXBuffer* saxBuffer = saxBufferManager->getSAXBuffer(this->sax_parient->getFileName()+".sax");

//mean 方法应用了
        vector<double> avg;    vector<double> std;    vector<int> length;  vector<double> std_short; vector<int>length_short;
        if(flag_my_method){

            vector<double> average=vector<double>(this->sax_mean.size());
            SAX::approximate_value_from_SAX_mybase(this->sax_mean,average);
            auto ts=  PERMU::minus__(timeSeries, average);
            F::get_mu_short_std_list_according_to_idx(this->current_arrangemnt, ts, avg,  std_short,  length,length_short );
        }else{
            CalcUtil::avgBySegments(timeSeries, points,avg);
        }
        vector<sax_type>sax=SAX::sax_from_paa(avg,points.size());

        int startpos= (pos-1) * global_sax_length;
        for (int i=0; i < global_sax_length; i++){
            saxBuffer->newbufferedList.at(this->sax_pos_idx).at(i+startpos)=sax.at(i);
        }

//前0。8有，但后面没有
        if (!flag_my_method) return;
        if (pos>global_max_save_count){
            return;
        }

        //计算方差，不过方差本身比较微妙
        //方案非常简单，就是在倒数五分之一的部分加入方差量作为额外的校验值，理论上可以有更好的效果，


        if(flag_my_method){



        }else{
            CalcUtil::devBySegments(timeSeries,points,std);


            for (int i=0;i<global_short_sax_length;i++){
                double avg_std=0;
                int from=MYNode::getSegmentStart(short_points, i);
                int to=MYNode::getSegmentEnd(short_points, i);
                for (int j=0;j<points.size();j++){
                    int fromIdx=MYNode::getSegmentStart(points,j);
                    int toIdx=MYNode::getSegmentEnd(points,j);
                    if (toIdx<=from) continue;
                    if (fromIdx>=to) break;
                    avg_std+= std[j] * (toIdx - fromIdx);
                }
                avg_std/=(to-from);
                std_short.emplace_back(avg_std);
            }
        }
        if (short_sax_length==4){
            //啥都不干
        }
        else if (short_sax_length==1){
            double std_short_short=0;
            std_short_short += std_short.at(0)*length_short.at(0);
            std_short_short += std_short.at(1)*length_short.at(1);
            std_short_short += std_short.at(2)*length_short.at(2);
            std_short_short += std_short.at(3)*length_short.at(3);
            std_short_short/=global_ts_length;
            std_short.at(0)=std_short_short;
        }
        else{
            cout<<"the code is not written"<<endl;
            exit(4);
        }

        //std_short_sax 的长度完全决定了short sax 的长度 short_sax_length
        vector<sax_type>  std_short_sax=SAX::sax_from_paa(std_short,short_sax_length);
        int inversePos=global_ts_cont_per_node_threashold*global_sax_length-(pos)*std_short_sax.size(); //16*1000 -4*1

        for (int i=0;i<std_short_sax.size();i++){
            //if (saxBuffer->newbufferedList[this->sax_pos_idx][i+inversePos]!=0){
                //cout<<"worng appandix_zone"<<endl; 重写的时候必然覆盖
                //exit(4);
            //}
            saxBuffer->newbufferedList.at(this->sax_pos_idx).at(inversePos+i)=std_short_sax.at(i);
        }
        return;
    }


    //当数据数量比较多的时候，重新刷新sax 表示：此时mean 和 batch 均已经发生变化
    void refresh_sax_buffer(vector<vector<double>>& tss,vector<short>& points,vector<short>& short_points,int short_sax_length){
        this->set_base(tss);
        //刷新所有的sax 表示
        for (int i=0;i<tss.size();i++){
            append_to_sax_buffer(tss.at(i),points,short_points,i+1,short_sax_length);
        }


    }





    //加入sax表示,但是这个表示不均匀，同时包含均值
    void final_append_to_sax_buffer(vector<double>& timeSeries,vector<short>& points,vector<short>& short_points){

        SAXBufferManager* saxBufferManager = SAXBufferManager::getInstance();
        SAXBuffer* saxBuffer = saxBufferManager->getSAXBuffer(this->sax_parient->getFileName()+".sax");

        vector<double> avg;  CalcUtil::avgBySegments(timeSeries, points,avg);
        auto sax=SAX::sax_from_paa(avg,points.size());



        int startpos= (this->current_node_size-1) * global_sax_length;
        for (int i=0; i < global_sax_length; i++){
            saxBuffer->newbufferedList.at(this->sax_pos_idx).at(i+startpos)=sax.at(i);
        }

//前0。8有，但后面没有
        if (this->current_node_size>global_max_save_count){
            return;
        }

        //计算方差，不过方差本身比较微妙
        //方案非常简单，就是在倒数五分之一的部分加入方差量作为额外的校验值，理论上可以有更好的效果，
        vector<double> std; CalcUtil::devBySegments(timeSeries,points,std);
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
                avg_std+= std[j] * (toIdx - fromIdx);
            }
            avg_std/=(to-from);
            std_short.emplace_back(avg_std);
        }

        auto std_short_sax=SAX::sax_from_paa(std_short,std_short.size());

        int inversePos=global_ts_cont_per_node_threashold*global_sax_length-(this->current_node_size)*global_short_sax_length; //16*1000 -4*1

        for (int i=0;i<global_short_sax_length;i++){
            if (saxBuffer->newbufferedList[this->sax_pos_idx][i+inversePos]!=0){
                cout<<"worng appandix_zone"<<endl;
                exit(4);
            }
            saxBuffer->newbufferedList.at(this->sax_pos_idx).at(i+inversePos)=std_short_sax.at(i);
        }



        return;
    }



    //向节点插入序列
    void CZM_insert(vector<double>& timeSeries){


        global_list.at(this->ID).emplace_back(timeSeries);


        updateStatistics(timeSeries);//update_sketch_std 该节点每个segment的均值方差上下界信息
        if (isTerminal()) {
            if (threshold == global_list.at(this->ID).size()) {   //do v_split_plan
                splitPolicy =  SplitPolicy();
                //init the vars used in loop
                double maxDiffValue = DOUBLE_MAX_VALUE * -1;
                double avg_children_range_value = 0;
                short horizontalSplitPoint = -1; //default not do horizontal v_split_plan

                // 检查所有潜在的分割策略for each segment 代表着在某一分段，将所有序列二分
                for (int i = 0; i < nodeSplitPoints.size(); i++) {
                    double nodeRangeValue = MeanStdevRange::calc(nodeSegmentSketches[i], getSegmentLength(nodeSplitPoints, i));
                    //v_split_plan policy均值划分和方差划分
                    for (int pid = 0; pid < nodeSegmentSplitPolicies.size(); pid++) {
                        AbstractSplitPolicy* nodeSegmentSplitPolicy = nodeSegmentSplitPolicies[pid];
                        vector<NodeSegmentSketch> childNodeSegmentSketches = nodeSegmentSplitPolicy->split(nodeSegmentSketches[i]); //划分之后的两段
                        vector<double> rangeValues = vector<double>(childNodeSegmentSketches.size());
                        for (int k = 0; k < childNodeSegmentSketches.size(); k++) {
                            NodeSegmentSketch childNodeSegmentSketch = childNodeSegmentSketches[k];
                            rangeValues[k] = MeanStdevRange::calc(childNodeSegmentSketch, getSegmentLength(nodeSplitPoints, i));
                        }
                        avg_children_range_value = CalcUtil::avg(rangeValues); //求取分割前后之差

                        double diffValue = nodeRangeValue - avg_children_range_value;
                        if (diffValue > maxDiffValue) {
                            maxDiffValue = diffValue;
                            splitPolicy.splitFrom = getSegmentStart(nodeSplitPoints, i);
                            splitPolicy.splitTo = getSegmentEnd(nodeSplitPoints, i);
                            splitPolicy.indicatorIdx = nodeSegmentSplitPolicy->getIndicatorSplitIdx();
                            splitPolicy.indicatorSplitValue = nodeSegmentSplitPolicy->getIndicatorSplitValue();
                            splitPolicy.setNodeSegmentSplitPolicy(pid);
                        }
                    }
                }

//                System.out.println("before maxDiffValue = " + maxDiffValue);

                //wy add trade off for horizontal v_split_plan 垂直划分被置于一个优先级靠后的位置
                maxDiffValue = maxDiffValue * 2;
/*
                //for every hsNodeSegmentSketches
                for (int i = 0; i < hsNodePoints.size(); i++) {
                    //for each segment
                    double nodeRangeValue = MeanStdevRange::calc(hsNodeSegmentSketches[i], getSegmentLength(hsNodePoints, i));

                    //for every v_split_plan policy：其实只有两个 均值和方差 ，
                    for (int pid = 0; pid < nodeSegmentSplitPolicies.size(); pid++) {
                        AbstractSplitPolicy* hsNodeSegmentSplitPolicy = nodeSegmentSplitPolicies[pid];
                        vector<NodeSegmentSketch> childNodeSegmentSketches = hsNodeSegmentSplitPolicy->split(hsNodeSegmentSketches[i]); //TODO vector 拷贝问题 使用  hsNodeSegmentSplitPolicy 划分 均值或者方差
                        vector<double> rangeValues = vector<double>(childNodeSegmentSketches.size());
                        for (int k = 0; k < childNodeSegmentSketches.size(); k++) {
                            NodeSegmentSketch childNodeSegmentSketch = childNodeSegmentSketches[k];
                            rangeValues[k] = MeanStdevRange::calc(childNodeSegmentSketch, getSegmentLength(hsNodePoints, i));
                        }

                        avg_children_range_value = CalcUtil::avg(rangeValues);

                        double diffValue = nodeRangeValue - avg_children_range_value;
                        if (diffValue > maxDiffValue) {
//                            System.out.println("diffValue = " + diffValue);
                            maxDiffValue = diffValue;
                            splitPolicy.splitFrom = getSegmentStart(hsNodePoints, i);
                            splitPolicy.splitTo = getSegmentEnd(hsNodePoints, i);
                            splitPolicy.indicatorIdx = hsNodeSegmentSplitPolicy->getIndicatorSplitIdx();
                            splitPolicy.indicatorSplitValue = hsNodeSegmentSplitPolicy->getIndicatorSplitValue();
                            splitPolicy.setNodeSegmentSplitPolicy(pid);

                            //真正需要添加的划分点，from 或者 to？ ,初始值为负值，所以
                            horizontalSplitPoint = getHorizontalSplitPoint(nodeSplitPoints, splitPolicy.splitFrom, splitPolicy.splitTo);
                        }
                    }
                }

//                System.out.println("horizontalSplitPoint = " + horizontalSplitPoint);
//                System.out.println("splitPolicy.getVerticalSplitPolicy().getClass().getSimpleName() = " + splitPolicy.getNodeSegmentSplitPolicy().getClass().getSimpleName());
*/
                vector<short> childNodePoint;
                if (horizontalSplitPoint < 0) //not hs，此时序列划分不变
                {
                    childNodePoint=nodeSplitPoints;//TODO check

                } else { //hs :垂直划分，此时序列划分后的数量加一，并且排序使得原序列有序
                    childNodePoint = vector<short>(nodeSplitPoints.size() + 1);
                    std::copy(&nodeSplitPoints[0], &nodeSplitPoints[0] + nodeSplitPoints.size(), &childNodePoint[0]); //TODO check
                    childNodePoint[childNodePoint.size() - 1] = horizontalSplitPoint;
                    sort(childNodePoint.begin(),childNodePoint.end());//todo check
                }

                //init children node
                left = new MYNode(this);
                left->initSegments(childNodePoint);
                left->isLeft = true;
                if (global_list.size()==left->ID){
                    global_list.emplace_back(vector<vector<double>>());
                }

                right = new MYNode(this);
                right->initSegments(childNodePoint);
                right->isLeft = false;
                if (global_list.size()==right->ID){
                    global_list.emplace_back(vector<vector<double>>());
                }

                //将所有数据分配到子节点，并删除已有文件

                auto list=global_list.at(this->ID);
                auto size =global_list.at(this->ID).size();
                for (int i = 0; i < size; i++) {
                    if (splitPolicy.routeToLeft(list.at(i))){
                        left->CZM_insert(list.at(i));
                    }

                    else{
                        right->CZM_insert(list.at(i));
                    }

                }

            }
        } else { //非叶节点，继续寻找
            if (splitPolicy.routeToLeft(timeSeries)){
                left->CZM_insert(timeSeries);
            }

            else{
                right->CZM_insert(timeSeries);
            }

        }
    }

//拿到所有的sketch
    void CZM_get_all_leaf_sketch(vector<vector<NodeSegmentSketch>>& ret_sketches,vector<vector<short>>& ret_points){
        if (this->isTerminal()){
            ret_sketches.emplace_back(this->nodeSegmentSketches);
            ret_points.emplace_back(this->nodeSplitPoints);
        } else{
            this->left->CZM_get_all_leaf_sketch(ret_sketches,ret_points);
            this->right->CZM_get_all_leaf_sketch(ret_sketches,ret_points);
        }
        return;
    }

    //向节点插入序列
    void insert(vector<double>& timeSeries){
        updateStatistics(timeSeries);//update_sketch_std 该节点每个segment的均值方差上下界信息 ..// this->current_node_size++
        if (tree_root!=nullptr){
            update_advanced_tree_info(timeSeries);
        }


        if (isTerminal()) {
            append_to_buffer(timeSeries);//加入节点buffer
            append_to_sax_buffer(timeSeries,global_sax_points,global_short_sax_points,this->current_node_size,global_short_sax_length); //1-1000


            if (flag_my_method){
                if (this->current_node_size==801){
                    FileBufferManager* fileBufferManager = FileBufferManager::getInstance();
                    FileBuffer* fileBuffer = fileBufferManager->getFileBuffer(getFileName());
                    vector<vector<double>> tss; fileBuffer->getAllTimeSeries(tss);
                    this->refresh_sax_buffer(tss,global_sax_points,global_short_sax_points,1);
                }

                if ((this->base_set_size<500)&&(current_node_size>=2*this->base_set_size)){
                    FileBufferManager* fileBufferManager = FileBufferManager::getInstance();
                    FileBuffer* fileBuffer = fileBufferManager->getFileBuffer(getFileName());
                    vector<vector<double>> tss; fileBuffer->getAllTimeSeries(tss);
                    this->refresh_sax_buffer(tss,global_sax_points,global_short_sax_points,global_short_sax_length);
                }
            }




            SAXBufferManager* saxBufferManager = SAXBufferManager::getInstance();
            SAXBuffer* saxBuffer = saxBufferManager->getSAXBuffer(this->sax_parient->getFileName()+".sax");

            if (threshold == current_node_size) {   //do v_split_plan
                string fileName = getFileName();
                splitPolicy =  SplitPolicy();

                //init the vars used in loop
                double maxDiffValue = DOUBLE_MAX_VALUE * -1;
                double avg_children_range_value = 0;
                short horizontalSplitPoint = -1; //default not do horizontal v_split_plan

                // 检查所有潜在的分割策略for each segment 代表着在某一分段，将所有序列二分
                for (int i = 0; i < nodeSplitPoints.size(); i++) {
                    double nodeRangeValue = MeanStdevRange::calc(nodeSegmentSketches[i], getSegmentLength(nodeSplitPoints, i));
                    //v_split_plan policy均值划分和方差划分
                    for (int pid = 0; pid < nodeSegmentSplitPolicies.size(); pid++) {
                        if (pid==1) continue;
                        AbstractSplitPolicy* nodeSegmentSplitPolicy = nodeSegmentSplitPolicies[pid];
                        vector<NodeSegmentSketch> childNodeSegmentSketches = nodeSegmentSplitPolicy->split(nodeSegmentSketches[i]); //划分之后的两段
                        vector<double> rangeValues = vector<double>(childNodeSegmentSketches.size());
                        for (int k = 0; k < childNodeSegmentSketches.size(); k++) {
                            NodeSegmentSketch childNodeSegmentSketch = childNodeSegmentSketches[k];
                            rangeValues[k] = MeanStdevRange::calc(childNodeSegmentSketch, getSegmentLength(nodeSplitPoints, i));
                        }
                        avg_children_range_value = CalcUtil::avg(rangeValues); //求取分割前后之差

                        double diffValue = nodeRangeValue - avg_children_range_value;
                        if (diffValue > maxDiffValue) {
                            maxDiffValue = diffValue;
                            splitPolicy.splitFrom = getSegmentStart(nodeSplitPoints, i);
                            splitPolicy.splitTo = getSegmentEnd(nodeSplitPoints, i);
                            splitPolicy.indicatorIdx = nodeSegmentSplitPolicy->getIndicatorSplitIdx();
                            splitPolicy.indicatorSplitValue = nodeSegmentSplitPolicy->getIndicatorSplitValue();
                            splitPolicy.setNodeSegmentSplitPolicy(pid);
                        }
                    }
                }

//                System.out.println("before maxDiffValue = " + maxDiffValue);

                //wy add trade off for horizontal v_split_plan 垂直划分被置于一个优先级靠后的位置
                maxDiffValue = maxDiffValue * 2;

                //for every hsNodeSegmentSketches
                for (int i = 0; i < hsNodePoints.size(); i++) {
                    //for each segment
                    double nodeRangeValue = MeanStdevRange::calc(hsNodeSegmentSketches[i], getSegmentLength(hsNodePoints, i));

                    //for every v_split_plan policy：其实只有两个 均值和方差 ，
                    for (int pid = 0; pid < nodeSegmentSplitPolicies.size(); pid++) {
                        AbstractSplitPolicy* hsNodeSegmentSplitPolicy = nodeSegmentSplitPolicies[pid];
                        vector<NodeSegmentSketch> childNodeSegmentSketches = hsNodeSegmentSplitPolicy->split(hsNodeSegmentSketches[i]); //TODO vector 拷贝问题 使用  hsNodeSegmentSplitPolicy 划分 均值或者方差
                        vector<double> rangeValues = vector<double>(childNodeSegmentSketches.size());
                        for (int k = 0; k < childNodeSegmentSketches.size(); k++) {
                            NodeSegmentSketch childNodeSegmentSketch = childNodeSegmentSketches[k];
                            rangeValues[k] = MeanStdevRange::calc(childNodeSegmentSketch, getSegmentLength(hsNodePoints, i));
                        }

                        avg_children_range_value = CalcUtil::avg(rangeValues);

                        double diffValue = nodeRangeValue - avg_children_range_value;
                        if (diffValue > maxDiffValue) {
//                            System.out.println("diffValue = " + diffValue);
                            maxDiffValue = diffValue;
                            splitPolicy.splitFrom = getSegmentStart(hsNodePoints, i);
                            splitPolicy.splitTo = getSegmentEnd(hsNodePoints, i);
                            splitPolicy.indicatorIdx = hsNodeSegmentSplitPolicy->getIndicatorSplitIdx();
                            splitPolicy.indicatorSplitValue = hsNodeSegmentSplitPolicy->getIndicatorSplitValue();
                            splitPolicy.setNodeSegmentSplitPolicy(pid);

                            //真正需要添加的划分点，from 或者 to？ ,初始值为负值，所以
                            horizontalSplitPoint = getHorizontalSplitPoint(nodeSplitPoints, splitPolicy.splitFrom, splitPolicy.splitTo);
                        }
                    }
                }

//                System.out.println("horizontalSplitPoint = " + horizontalSplitPoint);
//                System.out.println("splitPolicy.getVerticalSplitPolicy().getClass().getSimpleName() = " + splitPolicy.getNodeSegmentSplitPolicy().getClass().getSimpleName());

                vector<short> childNodePoint;
                if (horizontalSplitPoint < 0) //not hs，此时序列划分不变
                {
                    childNodePoint=nodeSplitPoints;//TODO check

                } else { //hs :垂直划分，此时序列划分后的数量加一，并且排序使得原序列有序
                    childNodePoint = vector<short>(nodeSplitPoints.size() + 1);
                    std::copy(&nodeSplitPoints[0], &nodeSplitPoints[0] + nodeSplitPoints.size(), &childNodePoint[0]); //TODO check
                    childNodePoint[childNodePoint.size() - 1] = horizontalSplitPoint;
                    sort(childNodePoint.begin(),childNodePoint.end());//todo check
                }



                //init children node
                left = new MYNode(this);
                left->initSegments(childNodePoint);
                left->isLeft = true;
                left->sax_parient=nullptr;
                left->sax_pos_idx=-1;

                right = new MYNode(this);
                right->initSegments(childNodePoint);
                right->isLeft = false;
                right->sax_parient=nullptr;
                right->sax_pos_idx=-1;

                //更新sax 信息
                this->leaf_split_sax(this->left, this->right);
                //cout<<"split"<<endl;


                //生成子节点的advance tree
                left->tree_root=  left->bulid_advanced_tree(0);
                right->tree_root= right->bulid_advanced_tree(0);



                //消除 advanced tree
                this->to_non_leaf_node();




                //将所有数据分配到子节点，并删除已有文件
                FileBufferManager* fileBufferManager = FileBufferManager::getInstance();
                FileBuffer* fileBuffer = fileBufferManager->getFileBuffer(getFileName());
                vector<vector<double>> list; fileBuffer->getAllTimeSeries(list);
                auto size =list.size();
                vector<vector<double>> r_list;
                vector<vector<double>> l_list;
                for (int i = 0; i < size; i++) {
                    if (splitPolicy.routeToLeft(list.at(i))){
                        l_list.emplace_back(list.at(i));
                    }
                    else{
                        r_list.emplace_back(list.at(i));
                    }
                }

                if (flag_my_method) left->set_base(l_list);
                for (int i=0;i<l_list.size();i++){
                    //如果方法还可以的话，我们就直接搞了
                    left->insert(l_list.at(i));
                }

                if (flag_my_method) right->set_base(r_list);
                for (int i=0;i<r_list.size();i++){
                    right->insert(r_list.at(i));
                }

                this->sax_mean.clear();
                this->current_arrangemnt.clear();
                fileBufferManager->DeleteFile(getFileName());


            }
        } else { //非叶节点，继续寻找
            if (splitPolicy.routeToLeft(timeSeries))
                left->insert(timeSeries);
            else
                right->insert(timeSeries);
        }
    }

    static short getHorizontalSplitPoint(vector<short>& points, short from, short to) {
        if (find(points.begin(),points.end(),to)==points.end()) { //没找到的话就返回to，代表每个seg的终止点，（第一个seg）
            return to;
        } else                                          //找到了之后返回最后一个seg
            return from;
    }





    //增量式更新每个segment均值和方差的边界
    void updateStatistics(vector<double>& timeSeries) {
        current_node_size++;
        //update_sketch_std nodeSegmentSketches
        for (int i = 0; i < nodeSplitPoints.size(); i++) {
            Mean_StdSketcher::updateSketch(nodeSegmentSketches[i], timeSeries, getSegmentStart(nodeSplitPoints, i), getSegmentEnd(nodeSplitPoints, i));
        }

        //update_sketch_std hsNodeSegmentSketches
        for (int i = 0; i < hsNodePoints.size(); i++) {
            Mean_StdSketcher::updateSketch( hsNodeSegmentSketches[i], timeSeries, getSegmentStart(hsNodePoints, i), getSegmentEnd(hsNodePoints, i));
        }
        return;
    }








    //更新base 数据
    void set_base(vector<vector<double>>& list){
        this->base_set_size=list.size();

        //期望值应该是 1000/2
        //数据数量太少，没有代表性，不进行 轮换，此时有均值就够了

        /*
        if (list.size()<=1){
            auto average=PERMU::base_data(list);
            this->sax_mean=SAX::mysax_from_paa(  average,average.size());
            this->current_arrangemnt =ARRA::get_base_mask(global_ts_length,global_sax_length);
            return;
        }*/





        // //计算目前为止目前全部的均值,并且转为SAX
        auto average=PERMU::base_data(list);
        this->sax_mean=SAX::mysax_from_paa(  average,average.size());
        SAX::approximate_value_from_SAX_mybase(this->sax_mean,average);

        vector<vector<double>>tss=list;
        for (int i = 0; i < list.size(); i++) {
            tss.at(i) = PERMU::minus__(list.at(i), average);
        }

        //得到基础偏移
        vector<double> base_ts=vector<double>();
        for (int i=0;i<global_ts_length;i++){
            base_ts.emplace_back(i);
        }
        auto base_arr =ARRA::get_arrangement_FIXED_SEGMENTS(base_ts,global_sax_length);

       // My_timer timer;
        //timer.clear();
        //timer.resume();
        auto base_arrangement=ARRA::get_base_mask(global_ts_length,global_sax_length);
        auto arrangemnt_binary = ARRA::l_batch_swap_imp__(tss, base_arrangement, global_sax_length, 10, 1.001);
        //timer.suspend();
        //cout<<timer.getTime()<<"s"<<endl;
        F::check(arrangemnt_binary);
        this->current_arrangemnt=arrangemnt_binary;
    }






    static double min(vector<double>& values){
        double ret = values.at(0);
        for (int i = 0; i < values.size(); i++) {
            double value = values.at(i);
            if (value < ret)
                ret = value;
        }
        return ret;
    }

    int minIdx(vector<double>& values) {
        double ret = values.at(0);
        int retIdx = 0;
        for (int i = 0; i < values.size(); i++) {
            double value = values.at(i);
            if (value < ret) {
                ret = value;
                retIdx = i;
            }
        }
        return retIdx;
    }

    double max(vector<double>& values) {
        double ret = values[0];
        for (int i = 0; i < values.size(); i++) {
            double value = values.at(i);
            if (value > ret)
                ret = value;
        }
        return ret;
    }

    static int maxIdx(vector<double>& values) {
        double ret = values[0];
        int retIdx = 0;
        for (int i = 0; i < values.size(); i++) {
            double value = values.at(i);
            if (value > ret) {
                ret = value;
                retIdx = i;
            }
        }
        return retIdx;
    }

    string getFileName() {
        if (this->bufferFileName.length()>2){

        }
        else{
            string ret = indexPath;
            ret.reserve(32);
            if (indexPath.at(indexPath.length() - 1) != (File_Separator))
                ret +=  File_Separator;
            ret += to_string(level) ;
            if (!this->isRoot()) {
                //add parent v_split_plan policy
                ret+="_";   ret+=parent->splitPolicy.getNodeSegmentSplitPolicy()->name; ret+="_";
                ret+="(" + to_string(parent->splitPolicy.splitFrom) + "," + to_string(parent->splitPolicy.splitTo) + ",";
                ret        += formatDouble(parent->splitPolicy.indicatorSplitValue, MAX_DOUBLE_STR_LENGTH) + ")";
                if (isLeft)
                    ret +=  "_L";
                else
                    ret +=  "_R";
            }
            ret +=  "_" + formatInt(getSegmentSize(), MAX_SEGLENGTH_STR)+ "_"+to_string(ID); //增加了ID，这样的话node的编号就必须是唯一的了

            this->bufferFileName=ret;
        }

        return  this->bufferFileName;
    }

    static string formatInt(int value, int length) {
        string ret = to_string(value);
        if (ret.length() > length) {
            cerr<<"exceed length:" << length<<endl;
        }
        return ret;
    }

    static string formatDouble(double value, int length) {
        string ret = to_string(value);
        if (ret.length() > length) {
            ret = ret.substr(0, length - 1);
        }
        return ret;
    }

    //节点的划分方式
    void initSegments(vector<short>& segmentPoints) {

        //System.arraycopy(segmentPoints, 0, this->nodeSplitPoints, 0, segmentPoints.current_node_size());
        //public static void arraycopy(Object source_arr, int sourcePos, Object dest_arr, int destPos, int len)
        // copy (InputIterator first, InputIterator last, OutputIterator result);
        // range [first,last) into the range beginning at result.
        //std::copy(&nodeSplitPoints[0], &nodeSplitPoints[0]+nodeSplitPoints.current_node_size(), &childNodePoint[0]); //TODO check
        this->nodeSplitPoints=segmentPoints;

        this->hsNodePoints = CalcUtil::v_split_plan(segmentPoints, (short) 1); //max length is 1

        //update_sketch_std nodeSegmentSketches and hsNodeSegmentSketches
        nodeSegmentSketches = vector<NodeSegmentSketch>(nodeSplitPoints.size());
        for (int i = 0; i < nodeSegmentSketches.size(); i++) {
            nodeSegmentSketches[i]=NodeSegmentSketch();
        }

        hsNodeSegmentSketches =vector<NodeSegmentSketch>(hsNodePoints.size());
        for (int i = 0; i < hsNodeSegmentSketches.size(); i++) {
            hsNodeSegmentSketches[i]=NodeSegmentSketch();
        }
        //构造初始setmean
        this->sax_mean=vector<sax_type>(global_ts_length,256/2);// 默认根节点不会使用sax进行查询，所以射程多少都无所谓
        //构造初始ve
        this->current_arrangemnt=vector<vector<bool>>(global_sax_length,vector<bool>(global_ts_length,false));
        for (int i=0;i<global_sax_length;i++){
            this->current_arrangemnt.at(i).at(0)=true;
        }
        return;
    }

    TreeInfo printTreeInfo() {
        //1.get total node
        //2.get terminal node(empty and not empty)
        //3.get average amount for none empty terminal node

        //using dept-first
        //init first level node
        TreeInfo tInfo = TreeInfo();
        vector<MYNode> list = vector<MYNode>();
        list.emplace_back(this);

        int totalCount = 0;
        int emptyNodeCount = 0;
        int noneEmptyNodeCount = 0;
        int tsCount = 0;
        int sumofLevel = 0;

        //stack
        while (!list.empty()) {
            //pop
            MYNode node = list.at(list.size() - 1);
            list.pop_back();

            totalCount++;

            if (node.isTerminal()) {
                //for terminal node
                if (node.current_node_size > 0) {
                    noneEmptyNodeCount++;
                    tsCount += node.current_node_size;
                    sumofLevel += node.level;
                } else
                    emptyNodeCount++;
            } else {
                //for internal node
                //push their children if it is internal node
                list.emplace_back(node.left);
                list.emplace_back(node.right);
            }
        }
        double avgLevel = sumofLevel / (double) noneEmptyNodeCount;
        double avgPerNode = tsCount / (noneEmptyNodeCount == 0 ? 1 : noneEmptyNodeCount);

        tInfo.setTotalCount(totalCount);
        tInfo.setTsCount(tsCount);
        tInfo.setEmptyNodeCount(emptyNodeCount);
        tInfo.setNoneEmptyNodeCount(noneEmptyNodeCount);
        tInfo.setAvgPerNode(avgPerNode);
        tInfo.setAvgLevel(avgLevel);
        return tInfo;
    }

    void toXml(MY_MXL& xml) {
        for (int i = 0; i < level; i++) {
            xml.append_to_buffer(" ");
        }
        xml.append_to_buffer("<node"); xml.append_to_buffer(" ");
        xml.append_to_buffer("level=\"" + to_string(level)); xml.append_to_buffer("\" ");
        xml.append_to_buffer("segmentSize=\"" + to_string(getSegmentSize())); xml.append_to_buffer("\" ");
        xml.append_to_buffer("isTerminal=\"" + to_string(isTerminal())); xml.append_to_buffer("\" ");
        xml.append_to_buffer("fileName=\"" + getFileName()); xml.append_to_buffer("\" ");
        xml.append_to_buffer("current_node_size=\"" + to_string(current_node_size)); xml.append_to_buffer("\" ");
        if (!isTerminal()) {
            xml.append_to_buffer("splitFrom=\"" + to_string(splitPolicy.splitFrom)); xml.append_to_buffer("\" ");
            xml.append_to_buffer("splitTo=\"" + to_string(splitPolicy.splitTo)); xml.append_to_buffer("\" ");
            xml.append_to_buffer("splitIndex=\"" + to_string(splitPolicy.indicatorIdx)); xml.append_to_buffer("\" ");
            xml.append_to_buffer("splitValue=\"" + to_string(splitPolicy.indicatorSplitValue)); xml.append_to_buffer("\" ");
            xml.append_to_buffer("splitPolicy=\"" +
                                 splitPolicy.getNodeSegmentSplitPolicy()->name); xml.append_to_buffer(
                    "\" ");

        }
        xml.append_to_buffer(" ");

        xml.append_to_buffer(">"); xml.append_to_buffer("\n");

        if (left != nullptr)
            left->toXml(xml);

        if (right != nullptr)
            right->toXml(xml);

        for (int i = 0; i < level; i++) {
            xml.append_to_buffer(" ");
        }
        xml.append_to_buffer("</node>"); xml.append_to_buffer("\n");
        return;
    }

    MYNode* approximateSearch(vector<double>& queryTs) {
        cout<<"this.getFileName() = " + this->getFileName()<<endl;
        if (isTerminal())
            return this;
        else //internal node
        {
            if (splitPolicy.routeToLeft(queryTs))
                return left->approximateSearch(queryTs);
            else
                return right->approximateSearch(queryTs);
        }
        return nullptr;
    }

    void saveTo(string fileName){
        MY_BASIC_FILE file=MY_BASIC_FILE(fileName);
        file.open_object_out();
        boost::archive::text_oarchive object_out(file.dataFileOut);
        object_out << *this;
        file.safe_close();
        return;

    }

    static MYNode* loadFrom(string fileName){
        MYNode * node =new MYNode();
        MY_BASIC_FILE file=MY_BASIC_FILE(fileName);
        file.open_object_in();
        boost::archive::text_iarchive object_in(file.dataFileIn);
        object_in>> *node;//必须映射到对象
        file.dataFileIn.close();
        //    file.safe_close(); 一定会eof，所以关了就完事了
        return node;
    }

    void saveToBinary(string fileName){
My_timer local; local.clear(); local.resume();
        MY_BASIC_FILE file=MY_BASIC_FILE(fileName);
        file.open_object_out_binary();
        boost::archive::binary_oarchive object_out(file.dataFileOut);
        object_out << *this;
        file.safe_close();
local.suspend(); cout << "MYNode.saveToBinary save index costs:" << local.getTime() << "s" << endl;  local.clear();
        return;
    }

    static MYNode* loadFromBinary(string fileName, string indexPath){
        My_timer local;   local.clear(); local.resume();
        MYNode * node =new MYNode();
        MY_BASIC_FILE file=MY_BASIC_FILE(fileName);
        file.open_object_in_binary();
        boost::archive::binary_iarchive object_in(file.dataFileIn);
        object_in>> *node;//必须映射到对象
        file.dataFileIn.close();
        node->indexPath=indexPath;
        //    file.safe_close(); 一定会eof，所以关了就完事了
        local.suspend(); cout << "MYNode.loadFromBinary load node cost:" << local.getTime() << "s" << endl;  local.clear();
        return node;
    }

    //释放以node 为根节点的所有node申请的内存
    static void release_memory(MYNode* node){
        if(node->isTerminal()){ //
            node->to_non_leaf_node();//消灭那啥
            delete node;
        } else{
            release_memory(node->left);
            release_memory(node->right);
            delete node;
        }
        return;
    }


    double minDist2_node_advanced_tree(vector<double> &queryTs);
};

class PqItem {
public:
    MYNode* node;
    double dist;
};

//用于node序列化
namespace boost {
    namespace serialization {
        template<class Archive>
        void serialize(Archive & ar, MYNode & node, const unsigned int version)
        {
            //simple done
            ar & node.threshold;
            ar & node.current_node_size;
            ar & node.level;
            ar & node.ID;
            ar & node.isLeft;
            ar & node.indexPath; //不支持静态变量的序列化？
            ar & node.bufferFileName; //不需要初始化
            ar & node.base_set_size; //


            //vector of  simple data ,just import the <vector>
            ar & node.nodeSplitPoints;
            ar & node.hsNodePoints;


            //pointers
            ar & node.parent;
            ar & node.left;
            ar & node.right;


            //sax
            ar &node.sax_parient;
            ar &node.is_sax_parient;
            ar &node.sax_pos_idx;
            ar &node.r_leaves;
            ar &node.l_leaves;
            ar &node.leave_count_sax;

//新的东西
            ar &node.sax_mean;
            ar &node.current_arrangemnt;

            //advanced tree
            ar &node.tree_root;


            //vector of class ,import <vector> and serizationl
            ar & node.nodeSegmentSketches; //done
            ar & node.hsNodeSegmentSketches; // done

            //ar & node.nodeSegmentSplitPolicies;  //done 非常复杂，因为基类指向两个派生类，而派生类有可能是异构的，所以不能直接放在vector 中间存储，只能使用指针进行存储

            //class
            ar & node.splitPolicy; //done

            //Note that saving an instance of the class bus_stop with one of the archive operators will
            // invoke the serialize function which saves classes.
            // Each of these in turn will be saved by invoking serialize in the definition of gps_position.
            // In this manner the whole data structure is saved by the application of an archive operator to just its root item
        }

    } // namespace serialization
} // namespace boost




#endif //MAIN_CPP_MYNODE_H
