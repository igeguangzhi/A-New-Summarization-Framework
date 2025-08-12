//
// Created by admin on 2022/9/11. 
//

#include "../globals.h"
#include "../Util/CalcUtil.h"
#include "SAXUtil.h"
#include "MYNode.h"
#ifndef MAIN_CPP_DISTTOOLS_H
#define MAIN_CPP_DISTTOOLS_H

/**
 * using avg and std
 * @param node
 * @param queryTs
 * @return
 * @throws IOException
 */
class DistTools {
public:
    static double minDist2node(MYNode* node, vector<double>& queryTs) {
            double sum = 0;
            //vector<short> points = node->nodeSplitPoints;
            vector<double> avg;  CalcUtil::avgBySegments(queryTs, node->nodeSplitPoints,avg);
            vector<double> stdDev;  CalcUtil::devBySegments(queryTs, node->nodeSplitPoints,stdDev);

            for (int i = 0; i < avg.size(); i++) {
                //use mean and standardDeviation to estimate the distance
                double tempDist = 0;
                //stdDev out the range of min std and max std
                if ((stdDev[i] - node->nodeSegmentSketches[i].indicators[2]) * (stdDev[i] - node->nodeSegmentSketches[i].indicators[3]) > 0) {
                    auto diff=min2(abs(stdDev[i] - node->nodeSegmentSketches[i].indicators[2]), abs(stdDev[i] - node->nodeSegmentSketches[i].indicators[3]));
                    tempDist += diff*diff;
                }

                //avg out the range of min mean and max mean
                if ((avg[i] - node->nodeSegmentSketches[i].indicators[0]) * (avg[i] - node->nodeSegmentSketches[i].indicators[1]) > 0) {
                    auto  diff=min2(abs(avg[i] - node->nodeSegmentSketches[i].indicators[0]), abs(avg[i] - node->nodeSegmentSketches[i].indicators[1]));
                    tempDist += diff*diff;
                }
                sum += tempDist * node->getSegmentLength(i);
            }
            sum = sqrt(sum);
            return sum;
    }








    /**
     * use only avg
     * @param node
     * @param queryTs
     * @return
     * @throws IOException
     */
    static double minDistByAvg(MYNode* node, vector<double>& queryTs) {// throws IOException
            double sum = 0;
            vector<short> points = node->nodeSplitPoints;
            vector<double> avg ; CalcUtil::avgBySegments(queryTs, points,avg);
            for (int i = 0; i < avg.size(); i++) {
                double tempDist = 0;
                if ((avg[i] - node->nodeSegmentSketches[i].indicators[0]) * (avg[i] - node->nodeSegmentSketches[i].indicators[1]) > 0) {
                    tempDist += pow(min2(abs(avg[i] - node->nodeSegmentSketches[i].indicators[0]), abs(avg[i] - node->nodeSegmentSketches[i].indicators[1])), 2);
                }
                sum += tempDist * node->getSegmentLength(i);
            }
            sum = sqrt(sum);
            return sum;
    }

    static double maxDist(MYNode* node, vector<double>& queryTs) {
        double sum = 0;
        vector<short> points = node->nodeSplitPoints;
        vector<double> avg; CalcUtil::avgBySegments(queryTs, points,avg);
        vector<double> stdDev; CalcUtil::devBySegments(queryTs, points,stdDev);

        for (int i = 0; i < avg.size(); i++) {
            double tempDist = 0;
            //using max std
            tempDist += pow(stdDev[i] + node->nodeSegmentSketches[i].indicators[2], 2);
            //max of (avg to min mean and max mean)
            tempDist += pow(max2(abs(avg[i] - node->nodeSegmentSketches[i].indicators[0]), abs(avg[i] - node->nodeSegmentSketches[i].indicators[1])), 2);
            sum += tempDist * node->getSegmentLength(i);
        }
        sum = sqrt(sum);
        return sum;
    }

    static double lowerBoundBy2Timeseries(vector<double>& ts1, vector<double>& ts2) {
        double avg1 = CalcUtil::avg(ts1);
        double stdDev1 = CalcUtil::deviation(ts1);
        double avg2 = CalcUtil::avg(ts2);
        double stdDev2 = CalcUtil::deviation(ts2);
        double lowerBound = sqrt(ts1.size() * (pow(stdDev1 - stdDev2, 2) + pow(avg1 - avg2, 2)));
        return lowerBound;
    }

    static double upperBoundBy2Timeseries(vector<double>& ts1, vector<double>& ts2) {
        double avg1 = CalcUtil::avg(ts1);
        double stdDev1 = CalcUtil::deviation(ts1);
        double avg2 = CalcUtil::avg(ts2);
        double stdDev2 = CalcUtil::deviation(ts2);
        double upperBound = sqrt(ts1.size() * (pow(stdDev1 + stdDev2, 2) + pow(avg1 - avg2, 2)));
        return upperBound;
    }
};



struct DistComparator{
    bool operator()(PqItem& item_1, PqItem& item_2) {
        bool r= item_1.dist < item_2.dist;
        return not r;
    }
};







#endif //MAIN_CPP_DISTTOOLS_H
