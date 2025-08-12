//
// Created by admin on 2022/9/10. 
//
#include <vector>
#include "../Util/CalcUtil.h"

using namespace std;
#ifndef MAIN_CPP_SKETCH_H
#define MAIN_CPP_SKETCH_H

/**
 * Created by IntelliJ IDEA.
 * User: wangyang
 * Date: 11-7-7
 * Time: 下午8:13
 * To change this template use File | Settings | File Templates.
 */


class SeriesSegmentSketch{
public:
    double mean; //indicators[0]
    double std; //indicators[1]
};

class NodeSegmentSketch{
    public:
    vector<indicator_type> indicators;
    NodeSegmentSketch(){
        indicators = vector<indicator_type>(4);                //float    todo
        indicators[0] = DOUBLE_MAX_VALUE * -1; //for max mean
        indicators[1] = DOUBLE_MAX_VALUE; //for min mean
        indicators[2] = DOUBLE_MAX_VALUE * -1; //for max stdev
        indicators[3] = DOUBLE_MAX_VALUE; //for min stdev
    }

};

class Mean_StdSketcher{
    public:
    static SeriesSegmentSketch doSketch(vector<double>& series, int fromIdx, int toIdx) {
        SeriesSegmentSketch seriesSegmentSketch = SeriesSegmentSketch();
        //seriesSegmentSketch.mean = (float) CalcUtil::avg(series, fromIdx, toIdx);
        //seriesSegmentSketch.std = (float) CalcUtil::deviation(series, fromIdx, toIdx);
        double mean,std;
        CalcUtil::calculate_mu_std<double>(&series[0], fromIdx, toIdx,&mean, &std);
        seriesSegmentSketch.mean=mean;
        seriesSegmentSketch.std=std;
        return seriesSegmentSketch;
    }

    static void updateSketch(NodeSegmentSketch& nodeSegmentSketch, vector<double>& series, int fromIdx, int toIdx) {
        SeriesSegmentSketch seriesSegmentSketch = Mean_StdSketcher::doSketch(series, fromIdx, toIdx);

        /*
        if (nodeSegmentSketch.indicators.empty()) //not initial
        {
            nodeSegmentSketch.indicators = vector<float>(4);                //float    todo
            nodeSegmentSketch.indicators[0] = DOUBLE_MAX_VALUE * -1; //for max mean
            nodeSegmentSketch.indicators[1] = DOUBLE_MAX_VALUE; //for min mean
            nodeSegmentSketch.indicators[2] = DOUBLE_MAX_VALUE * -1; //for max stdev
            nodeSegmentSketch.indicators[3] = DOUBLE_MAX_VALUE; //for min stdev
        }
         */

        nodeSegmentSketch.indicators[0] = max2(nodeSegmentSketch.indicators[0], seriesSegmentSketch.mean);
        nodeSegmentSketch.indicators[1] = min2(nodeSegmentSketch.indicators[1], seriesSegmentSketch.mean);
        nodeSegmentSketch.indicators[2] = max2(nodeSegmentSketch.indicators[2], seriesSegmentSketch.std);
        nodeSegmentSketch.indicators[3] = min2(nodeSegmentSketch.indicators[3], seriesSegmentSketch.std);

        return;
    }




};



//用于node序列化
namespace boost {
    namespace serialization {

        template<class Archive>
        void serialize(Archive & ar, NodeSegmentSketch & NSskt, const unsigned int version)
        {
            ar & NSskt.indicators;
            //base class
        }


    } // namespace serialization
} // namespace boost

#endif //MAIN_CPP_SKETCH_H
