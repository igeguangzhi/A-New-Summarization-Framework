#ifndef MAIN_CPP_IRANGE_H
#define MAIN_CPP_IRANGE_H
#include "../globals.h" 

class MeanStdevRange {
public:
     static double calc(NodeSegmentSketch sketch, int len) {
        double mean_width = sketch.indicators[0] - sketch.indicators[1];
        double stdev_upper = sketch.indicators[2];
        double stdev_lower = sketch.indicators[3];
        return len * (mean_width * mean_width + stdev_upper * stdev_upper);
    }
};









#endif //MAIN_CPP_IRANGE_H
