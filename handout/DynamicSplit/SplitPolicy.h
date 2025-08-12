//
// Created by admin on 2022/9/10.
// 

#ifndef MAIN_CPP_SPLITPOLICY_H
#define MAIN_CPP_SPLITPOLICY_H
#include "../globals.h"
#include "./Sketch.h"



/**
 * Created by IntelliJ IDEA.
 * User: wangyang
 * Date: 11-7-7
 * Time: 下午7:03
 * To change this template use File | Settings | File Templates.
 */

class AbstractSplitPolicy{//Serializable
public:

    string name="INODE";
    virtual vector<NodeSegmentSketch> split(NodeSegmentSketch nodeSegmentSketch)=0; //纯虚函数，不需要任何实现

    virtual int getIndicatorSplitIdx()=0;//如果没有等于0仍然需要在基类进行实现操作

    virtual double getIndicatorSplitValue()=0;

    virtual ~AbstractSplitPolicy(){

    }
};


class MeanNodeSegmentSplitPolicy: public AbstractSplitPolicy {
public:

    int indicatorSplitIdx = 0;
    double indicatorSplitValue=DOUBLE_MAX_VALUE;           //todo

    MeanNodeSegmentSplitPolicy(){
        this->name="mean"; //from father
    }

//均值划分
    vector<NodeSegmentSketch> split(NodeSegmentSketch nodeSegmentSketch) override  {
        indicator_type max_mean = nodeSegmentSketch.indicators[0];                //todo
        indicator_type min_mean = nodeSegmentSketch.indicators[1];
        indicatorSplitValue = (max_mean + min_mean) / 2;  //the mean value is v_split_plan value

        vector<NodeSegmentSketch> ret = vector<NodeSegmentSketch>(2); //v_split_plan into 2 node
        ret[0] = NodeSegmentSketch();
        ret[0].indicators = vector<indicator_type>(nodeSegmentSketch.indicators.size());  //todo
        ret[1] = NodeSegmentSketch();
        ret[1].indicators = vector<indicator_type>(nodeSegmentSketch.indicators.size());   //todo
        for (int i = 0; i < ret.size(); i++) {
            //System.arraycopy(nodeSegmentSketch.indicators, 0, ret[i].indicators, 0, ret[i].indicators.current_node_size());
            //public static void arraycopy(Object source_arr, int sourcePos, Object dest_arr, int destPos, int len)
            // copy (InputIterator first, InputIterator last, OutputIterator result);
            // range [first,last) into the range beginning at result.
            //std::copy(&nodeSplitPoints[0], &nodeSplitPoints[0]+nodeSplitPoints.current_node_size(), &childNodePoint[0]); //TODO check
            ret[i].indicators=nodeSegmentSketch.indicators;

        }

        ret[0].indicators[1] = indicatorSplitValue;
        ret[1].indicators[0] = indicatorSplitValue;
        return ret;  //To change body of implemented methods use File | Settings | File Templates.
    }



    int getIndicatorSplitIdx() {
        return indicatorSplitIdx;
    }

    double getIndicatorSplitValue() {       //todo
        return indicatorSplitValue;
    }

    ~MeanNodeSegmentSplitPolicy(){

    }
};

//方差划分
class StdevNodeSegmentSplitPolicy : public AbstractSplitPolicy{
public:
    int indicatorSplitIdx = 1;
    double indicatorSplitValue=DOUBLE_MAX_VALUE;

    StdevNodeSegmentSplitPolicy(){
        this->name="std"; //father
    }

    vector<NodeSegmentSketch> split(NodeSegmentSketch nodeSegmentSketch) {
        double max_stdev = nodeSegmentSketch.indicators[2];
        double min_stdev = nodeSegmentSketch.indicators[3];
        indicatorSplitValue =  ((max_stdev + min_stdev) / 2);  //the mean of stdeve value is v_split_plan value       todo

        vector<NodeSegmentSketch> ret = vector<NodeSegmentSketch>(2); //v_split_plan into 2 node
        ret[0] = NodeSegmentSketch();
        ret[0].indicators = vector<indicator_type>(nodeSegmentSketch.indicators.size());  //todo:
        ret[1] =  NodeSegmentSketch();
        ret[1].indicators = vector<indicator_type>(nodeSegmentSketch.indicators.size());  //todo:

        for (int i = 0; i < ret.size(); i++) {
            ret[i].indicators=nodeSegmentSketch.indicators;
        }

        ret[0].indicators[2] = indicatorSplitValue;
        ret[1].indicators[3] = indicatorSplitValue;
        return ret;  //To change body of implemented methods use File | Settings | File Templates.
    }

    int getIndicatorSplitIdx() {
        return indicatorSplitIdx;
    }

    double getIndicatorSplitValue() {           //todo:
        return indicatorSplitValue;
    }


    ~StdevNodeSegmentSplitPolicy(){

    }
};


class SplitPolicy {//Serializable
public:
    int splitFrom;
    int splitTo;
    int indicatorIdx;
    int nodeSegmentSplitPolicyID=0;
    double indicatorSplitValue;
    //AbstractSplitPolicy* nodeSegmentSplitPolicy; //因为具有多态性，所以必须使用基类指针，否则用不了



    AbstractSplitPolicy* getNodeSegmentSplitPolicy() {
        return nodeSegmentSplitPolicies.at(nodeSegmentSplitPolicyID);
    }

    void setNodeSegmentSplitPolicy(int  PolicyID) {
        this->nodeSegmentSplitPolicyID = PolicyID;
    }



    bool routeToLeft(vector<double>& series) {
        SeriesSegmentSketch seriesSegmentSketch = Mean_StdSketcher::doSketch(series, splitFrom, splitTo);
        if (indicatorIdx==0){
            return (seriesSegmentSketch.mean < indicatorSplitValue);
        }
        else if (indicatorIdx==1){
            return (seriesSegmentSketch.std < indicatorSplitValue);
        } else{
            cerr<<"In SplitPolicy.routeToLeft: wrong indicatorIdx"<<endl;
            return false;
        }

    }
};


//用于node序列化
namespace boost {
    namespace serialization {

        template<class Archive>
        void serialize(Archive & ar, SplitPolicy & sp, const unsigned int version)
        {
            //simple
            ar & sp.splitFrom;
            ar & sp.splitTo;
            ar & sp.indicatorIdx;
            ar & sp.nodeSegmentSplitPolicyID;
            ar & sp.indicatorSplitValue;


            //pointer to  class
            //ar.template register_type<MeanNodeSegmentSplitPolicy>();
            //ar.template register_type<StdevNodeSegmentSplitPolicy>();
            //ar & sp.nodeSegmentSplitPolicy; //done

            //Note that saving an instance of the class bus_stop with one of the archive operators will
            // invoke the serialize function which saves classes.
            // Each of these in turn will be saved by invoking serialize in the definition of gps_position.
            // In this manner the whole data structure is saved by the application of an archive operator to just its root item
        }
    } // namespace serialization
} // namespace boost





#endif //MAIN_CPP_SPLITPOLICY_H
