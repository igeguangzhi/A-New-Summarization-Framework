//
// Created by admin on 2022/9/11.
// 

#ifndef MAIN_CPP_TREEINFO_H
#define MAIN_CPP_TREEINFO_H
#include "../globals.h"


class TreeInfo {
private:
    int totalCount = 0;
    int emptyNodeCount = 0;
    int noneEmptyNodeCount = 0;
    int tsCount = 0;
    double avgLevel = 0;
    double avgPerNode = 0;
public:
    int getTotalCount() {
            return totalCount;
        }

    void setTotalCount(int totalCount) {
            this->totalCount = totalCount;
        }

    int getEmptyNodeCount() {
            return emptyNodeCount;
        }

    void setEmptyNodeCount(int emptyNodeCount) {
            this->emptyNodeCount = emptyNodeCount;
        }

    int getNoneEmptyNodeCount() {
            return noneEmptyNodeCount;
        }

    void setNoneEmptyNodeCount(int noneEmptyNodeCount) {
            this->noneEmptyNodeCount = noneEmptyNodeCount;
        }

    int getTsCount() {
            return tsCount;
        }

    void setTsCount(int tsCount) {
            this->tsCount = tsCount;
        }

    double getAvgLevel() {
            return avgLevel;
        }

    void setAvgLevel(double avgLevel) {
            this->avgLevel = avgLevel;
        }

    double getAvgPerNode() {
            return avgPerNode;
        }

    void setAvgPerNode(double avgPerNode) {
            this->avgPerNode = avgPerNode;
        }

};


#endif //MAIN_CPP_TREEINFO_H
