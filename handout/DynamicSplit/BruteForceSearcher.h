//
// Created by admin on 2022/9/13.
//

#ifndef MAIN_CPP_BRUTEFORCESEARCHER_H
#define MAIN_CPP_BRUTEFORCESEARCHER_H
#include "../globals.h"
#include "./DistTools.h"
#include "../Util/TimeSeriesAndDistUtil.h"

class BruteForceExactSearcher {
public:
    static void mainexec(vector<string> args)  {
            string fileName = args[0];
            string searchFileName = args[1];

            vector<double> dists = search(fileName, searchFileName);
            for (int i = 0; i < dists.size(); i++) {
                double dist = dists[i];
                cout<<"query"<<i<<endl;
                cout<<"dist="<< dist<<endl;

            }
            true_min_dist=dists;
    }

    static vector<double> search(string fileName, string searchFileName)  {
            vector<vector<double>> multiTs;  TimeSeriesFileUtil::readSeriesFromFile(searchFileName, global_query_count, global_ts_length, multiTs);
            return DistUtil::minDistBruteDforce(fileName, multiTs);
    }
};
#endif //MAIN_CPP_BRUTEFORCESEARCHER_H
