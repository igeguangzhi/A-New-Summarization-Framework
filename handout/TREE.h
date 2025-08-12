//
// Created by admin on 2024/9/15.
//

#include "Sketch.h"
#include "MYNode.h"
#ifndef MAIN_CPP_TREE_H
#define MAIN_CPP_TREE_H

class advanced_tree{
public:
    NodeSegmentSketch node_sketch;
    advanced_tree * l=nullptr;
    advanced_tree * r=nullptr;
    int from; int to;
    vector<short> split_point;


    //boost only
    advanced_tree(){

    }

    advanced_tree(int from,int to, NodeSegmentSketch nodeSegmentSketch){
        this-> from=from;
        this->to=to;
        this->node_sketch=nodeSegmentSketch;
    }

    static double min_dist2_mu(vector<double>& queryts,NodeSegmentSketch& node_sketch,int from,int to){


        double mean=CalcUtil::calculate_mu<double>(&queryts[0], from, to);
        double tempDist=0;
        if ((mean - node_sketch.indicators[0]) * (mean - node_sketch.indicators[1]) > 0) {
            auto  diff=min2(abs(mean - node_sketch.indicators[0]), abs(mean - node_sketch.indicators[1]));
            tempDist= diff*diff;
        }
        return tempDist*(to-from);
    }

    static double min_dist2_std(vector<double>& queryts,NodeSegmentSketch& node_sketch,int from,int to,vector<short>& nodeSplitPoints){

        vector<double> stdQ;  CalcUtil::devBySegments(queryts, nodeSplitPoints, stdQ);

        double avg_query_std=0;
        int size=stdQ.size();
        for (int i=0;i<size;i++){
            int fromIdx=MYNode::getSegmentStart(nodeSplitPoints, i);
            int toIdx=MYNode::getSegmentEnd(nodeSplitPoints, i);
            if (from<=fromIdx&&toIdx<=to){
                avg_query_std+= stdQ[i] * (toIdx - fromIdx);
            }
        }
        avg_query_std/=(to-from);


        double tempDist=0;
        if ((avg_query_std - node_sketch.indicators[2]) * (avg_query_std - node_sketch.indicators[3]) > 0) {
            auto diff=min2(abs(avg_query_std - node_sketch.indicators[2]), abs(avg_query_std - node_sketch.indicators[3]));
            tempDist = diff*diff;
        }
        return tempDist*(to-from);

    }




    //返回当前node 贡献均值距离
    static double min_dist2_mu(vector<double>& queryts,NodeSegmentSketch& node_sketch,int from,int to,vector<short>& nodeSplitPoints,vector<double>& meanQ){
        // SeriesSegmentSketch seriesSegmentSketch = Mean_StdSketcher::doSketch(queryts, from, to);

        double avg_mean=0;
        int size=meanQ.size();
        for (int i=0;i<size;i++){
            int fromIdx=MYNode::getSegmentStart(nodeSplitPoints, i);
            int toIdx=MYNode::getSegmentEnd(nodeSplitPoints, i);
            if (toIdx>to) break;
            if (from<=fromIdx){
                avg_mean+= meanQ[i] * (toIdx - fromIdx);
            }
        }
        avg_mean/=(to - from);


        double temp2=0;
        if (avg_mean > node_sketch.indicators[0]){
            temp2= avg_mean - node_sketch.indicators[0];
            temp2=temp2*temp2;
        } else if (avg_mean < node_sketch.indicators[1]){
            temp2= avg_mean - node_sketch.indicators[1] ;
            temp2=temp2*temp2;
        }


        return temp2*(to-from);
    }




    static double min_dist2_std(vector<double>& queryts,NodeSegmentSketch& node_sketch,int from,int to,vector<short>& nodeSplitPoints,vector<double>& stdQ){

        double avg_query_std=0;
        int size=stdQ.size();
        for (int i=0;i<size;i++){
            int fromIdx=MYNode::getSegmentStart(nodeSplitPoints, i);
            int toIdx=MYNode::getSegmentEnd(nodeSplitPoints, i);

            if (toIdx>to) break;
            if (from<=fromIdx){
                avg_query_std+= stdQ[i] * (toIdx - fromIdx);
            }

        }
        avg_query_std/=(to-from);


        double tempDist=0;
        //stdQ out the range of min std and max std
        if ((avg_query_std - node_sketch.indicators[2]) * (avg_query_std - node_sketch.indicators[3]) > 0) {
            auto diff=min2(abs(avg_query_std - node_sketch.indicators[2]), abs(avg_query_std - node_sketch.indicators[3]));
            tempDist = diff*diff;
        }
        return tempDist*(to-from);

    }


    static void check_dist(int from, int to,vector<double>query_ts,vector<double>data_ts,double dist_to_check){
        vector<double>diff_list=vector<double>();
        for (int i=0;i<query_ts.size();i++){
            diff_list.emplace_back(data_ts.at(i)-query_ts.at(i));
        }
        double sum2=0;
        for (int i=from;i<to;i++){
            sum2+=diff_list.at(i)*diff_list.at(i);
        }


        if (dist_to_check>1.001*sum2){
            cout<<"wrong"<<endl;
            exit(6);
        }
    }

    static double min_dist2_node_mean(advanced_tree* tree,vector<double>& queryts){
        double local_dist2= min_dist2_mu(queryts,tree->node_sketch,tree->from,tree->to);

        double l_dist= 0; double r_dist=0;
        if (tree->l!=nullptr){
            l_dist=min_dist2_node_mean(tree->l,queryts);
        }
        if (tree->r!= nullptr){
            r_dist=min_dist2_node_mean(tree->r,queryts);
        }
        if (local_dist2>l_dist+r_dist){
            //check_dist(tree->from,tree->to,queryts,data_ts,local_dist2);
            return  local_dist2;
        } else{
            //check_dist(tree->from,tree->to,queryts,data_ts,l_dist+r_dist);

            return l_dist+r_dist;
        }
    }





    static double min_dist2_node_mean_linear(advanced_tree* tree,vector<double>& queryts,vector<short>& points,vector<double>&meanQ ){
        //本节点的距离
        double local_dist2= min_dist2_mu(queryts,tree->node_sketch,tree->from,tree->to,points,meanQ);
/*
        if (tree->l== nullptr){
            fuck_value+=local_dist2;
            cout<<"from "<<tree->from<<" to "<<tree->to<<endl;
            cout<<tree->node_sketch.indicators[0]<<" "<<tree->node_sketch.indicators[1]<<endl;
        }
        */
        //下一节点的距离
        double l_dist= 0; double r_dist=0;
        if (tree->l!=nullptr){
            l_dist=min_dist2_node_mean_linear(tree->l,queryts,points,meanQ);
        }
        if (tree->r!= nullptr){
            r_dist=min_dist2_node_mean_linear(tree->r,queryts,points,meanQ);
        }
        if (local_dist2>l_dist+r_dist){
            //check_dist(tree->from,tree->to,queryts,data_ts,local_dist2);
            return  local_dist2;
        } else{
            //check_dist(tree->from,tree->to,queryts,data_ts,l_dist+r_dist);

            return l_dist+r_dist;
        }
    }



    static double min_dist2_node_std_linear(advanced_tree* tree,vector<double>& queryts,vector<short>& points,vector<double>&stdQ ){
        //本节点的距离
        double local_dist2= min_dist2_std(queryts,tree->node_sketch,tree->from,tree->to,points,stdQ);
        //下一节点的距离
        double l_dist= 0; double r_dist=0;
        if (tree->l!=nullptr){
            l_dist=min_dist2_node_std_linear(tree->l,queryts,points,stdQ);
        }
        if (tree->r!= nullptr){
            r_dist=min_dist2_node_std_linear(tree->r,queryts,points,stdQ);
        }
        if (local_dist2>l_dist+r_dist){
            return  local_dist2;
        } else{
            return l_dist+r_dist;
        }
    }

    //从叶子节点建树
    static advanced_tree *build_tree(MYNode *leaf_node, int seg_count, bool flag_use_leaf_seg) {

        if (!leaf_node->isTerminal()){
            cout<<"this is not a leaf node,"<<endl;
            exit(4);
        }
        //将所有的points弄过来
        MYNode* current_node=leaf_node;
        vector<vector<short>> pointList=vector<vector<short>>();

        if (flag_use_leaf_seg){

            while (current_node!=nullptr){
                if (pointList.empty()){
                    pointList.emplace_back(current_node->nodeSplitPoints);
                }
                else if(current_node->nodeSplitPoints.size()!=pointList.at(pointList.size()-1).size()) { //只记录使得points 数量增加的分裂方式
                    pointList.emplace_back(current_node->nodeSplitPoints);
                }

                current_node=current_node->parent;
            }
            vector<vector<short>>tmp=vector<vector<short>>();
            for (int i=pointList.size()-1;i>=0;i--){
                tmp.emplace_back(pointList.at(i));
            }
            pointList=tmp;

        }




        int  series_length=leaf_node->nodeSplitPoints.at(leaf_node->nodeSplitPoints.size()-1);
        NodeSegmentSketch ttmp=NodeSegmentSketch();
        advanced_tree * root=new advanced_tree(0,series_length,ttmp);
        build_through(root, pointList, seg_count,flag_use_leaf_seg,series_length);

        return root;
    }

    //从split point 找到分裂点
    static void split_node(advanced_tree* node,int split_point){
        if(node->from>=split_point||node->to<=split_point){
            cout<<"wrong split point at TREE::spit_node"<<endl;
            exit(4);
        }
        if (node->l==nullptr){//必然是一颗·二叉树，有左儿子也必然有右儿子，此时需要真的分裂

            NodeSegmentSketch ttmp=NodeSegmentSketch();
            node->l=new advanced_tree(node->from,split_point,ttmp);
            node->r=new advanced_tree(split_point,node->to,ttmp);


        } else{//递归就可以
            if (node->l->to<split_point){//todo check
                split_node(node->r,split_point);
            } else{
                split_node(node->l,split_point);
            }

        }


    }


    static void destroy(advanced_tree* node){
        if (node==nullptr) return;
        if (node->l==nullptr){
            delete node;
        }
        else{
            delete node->l;
            delete node->r;
            delete node;
        }

    }
    //沿根节点不断建树的过程，寻找leve 为i的节点到 level 为i+1的过程中插入的分类节点
    static void build_through(advanced_tree *root, vector<vector<short>> &pointList, int max_seg_count,bool flag_use_leaf_seg,int ts_length) {


        if (flag_use_leaf_seg){
            for (int level=0;level+1<pointList.size();level++){
                auto points=pointList.at(level);
                auto next_level_points=pointList.at(level+1);
                short dev_point=-1;
                for (auto d_point:next_level_points){
                    if (find(points.begin(),points.end(),d_point)==points.end()){
                        dev_point=d_point;
                    }
                }
                split_node(root,dev_point);
            }

            auto last_level=pointList.at(pointList.size()-1);
            int current_count=last_level.size();
            root->split_point=last_level;

            if (max_seg_count>current_count){
                int  length= last_level.at(last_level.size()-1);
                int seg_legth=length/max_seg_count;
                cout<<"debug: ";
                for (int i=1;i<=max_seg_count;i++){
                    int d_point=i*seg_legth;
                    if(find(last_level.begin(),last_level.end(),d_point)==last_level.end()){
                        cout<<d_point<<" ";
                        split_node(root,d_point);
                        root->split_point.emplace_back(d_point);

                    }
                }
                cout<<endl;

            }

            sort(root->split_point.begin(),root->split_point.end());
        }

        else{
            int current_count=0;
            if (max_seg_count>current_count){

                int seg_legth=ts_length/max_seg_count;
                cout<<"debug: ";
                for (int i=1;i<max_seg_count;i++){
                    int d_point=i*seg_legth;
                        cout<<d_point<<" ";
                        split_node(root,d_point);
                        root->split_point.emplace_back(d_point);
                }
                cout<<endl;
            }

            sort(root->split_point.begin(),root->split_point.end());
        }





        return;

    }



    static void update_sketch_mean(vector<double>&ts, advanced_tree* node){
        //更新本级
        //SeriesSegmentSketch seriesSegmentSketch = Mean_StdSketcher::doSketch(ts, node->from, node->to);
        double mean=CalcUtil::calculate_mu<double>(&(ts[0]),node->from,node->to);
        node->node_sketch.indicators[0] = max2(node->node_sketch.indicators[0], mean);// todo check
        node->node_sketch.indicators[1] = min2(node->node_sketch.indicators[1], mean);


        //更新子树
        if (node->l!= nullptr){
            update_sketch_mean(ts, node->l);
            update_sketch_mean(ts, node->r);
        }
        return;

    }


    static double update_sketch_mean_fast(vector<double>& ts, advanced_tree* node){
        if (node->l==nullptr){
            //SeriesSegmentSketch seriesSegmentSketch = Mean_StdSketcher::doSketch(ts, node->from, node->to);
            //double mean,std;
            //CalcUtil::calculate_mu_std<double>(&ts[0], node->from, node->to,&mean, &std);
            double mean=CalcUtil::calculate_mu<double>(&(ts[0]),node->from,node->to);
            node->node_sketch.indicators[0] = max2(node->node_sketch.indicators[0], mean);// todo check
            node->node_sketch.indicators[1] = min2(node->node_sketch.indicators[1], mean);
            return mean;
        } else{
            int l_length=node->l->to - node->l->from;
            int r_length= node->r->to - node->r->from;
            double this_mean= l_length * update_sketch_mean_fast(ts, node->l);
            this_mean+= r_length * update_sketch_mean_fast(ts, node->r);
            this_mean/=(l_length + r_length);
            node->node_sketch.indicators[0] = max2(node->node_sketch.indicators[0], this_mean);
            node->node_sketch.indicators[1] = min2(node->node_sketch.indicators[1], this_mean);
            return this_mean;
        }
    }


    static double update_sketch_std(vector<double>& ts, advanced_tree* node){
        if (node->l==nullptr){
            //SeriesSegmentSketch seriesSegmentSketch = Mean_StdSketcher::doSketch(ts, node->from, node->to);
            double mean,std;
            CalcUtil::calculate_mu_std<double>(&ts[0], node->from, node->to,&mean, &std);
            node->node_sketch.indicators[2] = max2(node->node_sketch.indicators[2], std);// todo check
            node->node_sketch.indicators[3] = min2(node->node_sketch.indicators[3], std);
            return std;
        } else{
            int l_length=node->l->to - node->l->from;
            int r_length= node->r->to - node->r->from;
            double this_std= l_length * update_sketch_std(ts, node->l);
            this_std+= r_length * update_sketch_std(ts, node->r);
            this_std/=(l_length + r_length);
            node->node_sketch.indicators[2] = max2(node->node_sketch.indicators[2], this_std);
            node->node_sketch.indicators[3] = min2(node->node_sketch.indicators[3], this_std);
            return this_std;
        }
    }

} ;


advanced_tree* MYNode::bulid_advanced_tree(int segments){
    advanced_tree* tree_root= advanced_tree::build_tree(this, segments,true);
    return  tree_root;
}


void MYNode::update_advanced_tree_info(vector<double>&ts ){

    advanced_tree::update_sketch_mean_fast(ts, this->tree_root);
//    advanced_tree::update_sketch_mean(ts, this->tree_root);

    advanced_tree::update_sketch_std(ts,this-> tree_root);
}


double MYNode::minDist2_node_advanced_tree( vector<double>& queryTs) {
    if (!this->isTerminal()){
        cout<<" this is not a leaf node"<<endl;
    }
    //double sum2_m=tree_root->min_dist2_node_mean(tree_root,queryTs);


    vector<double> stdQ;vector<double> meanQ;
    CalcUtil::dev_avgBySegments(queryTs, tree_root->split_point, meanQ, stdQ) ;
     //CalcUtil::devBySegments(queryTs, tree_root->split_point, stdQ);
       //  CalcUtil::avgBySegments(queryTs, tree_root->split_point, meanQ);

    double sum2_s=tree_root->min_dist2_node_std_linear(tree_root,queryTs,tree_root->split_point,stdQ);



    double  sum2_m=tree_root->min_dist2_node_mean_linear(tree_root, queryTs, tree_root->split_point,meanQ );

    /*
    if (abs(sum2_m-sum_222)>0.00001){
        cout<<sum2_m<<" "<<sum_222<<endl;
        exit(4);
    }
     */


    return  sqrt(sum2_s+sum2_m);
}

void MYNode::to_non_leaf_node() {
    advanced_tree::destroy(tree_root);
    tree_root=nullptr;
    return;
}


namespace boost {
    namespace serialization {
        template<class Archive>
        void serialize(Archive & ar, advanced_tree & tree, const unsigned int version)
        {
            //simple done
            ar & tree.node_sketch;
            ar & tree.l;
            ar & tree.r;
            ar & tree.from;
            ar & tree.to;
            ar & tree.split_point;
        }

    } // namespace serialization
} // namespace boost


#endif //MAIN_CPP_TREE_H
