//
// Created by admin on 2022/9/11.
//
#include "../globals.h"
#include "./MYNode.h"
#include "../Util/CalcUtil.h"
#include "../Util/TimeSeriesAndDistUtil.h"
#include "./DistTools.h"
#ifndef MAIN_CPP_INDEXAPPROXSEARCHER_H
#define MAIN_CPP_INDEXAPPROXSEARCHER_H
class IndexApproxSearcher {
public:
    static void mainexec(vector<string> args) {
        string searchFileName = "data\\Series_64_1000000.z.search_in_batch.txt";
        if (args.size() >= 1){
            searchFileName = args[0];
        }


        cout<<"searchFileName = " + searchFileName<<endl;

        string indexPath = "data\\Series_64_1000000.z.txt.idx_dyn_100_1";
        if (args.size() >= 2){
            indexPath = args[1];
        }



        cout<<"indexPath = " + indexPath<<endl;

        //File file = new File(indexPath);
        MY_BASIC_FILE file=MY_BASIC_FILE(indexPath);
        MYNode* newRoot;
        if (file.exists()) {
            string indexFileName = indexPath + "\\" + "root.idx";
            cout<< "reading idx fileName..." + indexFileName<<endl;
            newRoot = MYNode::loadFrom(indexFileName); //index 操作
        } else {
            cout<<"indexPath not exists! " + indexPath<<endl;
            return;
        }

        //int tsLength = TimeSeriesFileUtil::getTimeSeriesLength(searchFileName);
        //long long global_ts_count=TimeSeriesFileUtil::getTimeSeriesCount(searchFileName);
        int tsLength=global_ts_length;
        cout<<"tsLength = " << tsLength<<endl;

        cout<<"threshold = " << newRoot->threshold<<endl;
//        newRoot.printTreeInfo();
        int totalTsCount = newRoot->getSize();

        cout<<"###################approximate search_in_batch#################"<<endl;
        //int searchCount = (int) TimeSeriesFileUtil::getTimeSeriesCount(new File(searchFileName));
        int searchCount=global_ts_count;
        vector<double> levels = vector<double>(searchCount);
        vector<double> lowBoundErrRatios = vector<double>(searchCount);
        vector<double> lowBoundAvgErrRatios = vector<double>(searchCount);
        vector<double> proneRatios = vector<double>(searchCount);
        vector<double> approxErrRatios = vector<double>(searchCount);

        BinaryTimeSeriesReader timeSeriesReader =  BinaryTimeSeriesReader(searchFileName, global_ts_count, tsLength);
        timeSeriesReader.open();
        int c = 0;
        while (timeSeriesReader.hasNext()) {
            cout<<"************   " << (++c) << "   ******************"<<endl;
            vector<double> queryTs = timeSeriesReader.next();
            MYNode* node = newRoot->approximateSearch(queryTs);
            cout<<"node.level = " << node->level << endl;
            cout << "node.current_node_size = " << node->current_node_size << endl;

            double lowBound = DistTools::minDist2node(node, queryTs);
            double lowBoundByAvg = DistTools::minDistByAvg(node, queryTs);
            cout << "lowBoundByAvg = " << lowBoundByAvg << endl;
            cout << "lowBound = " << lowBound<<endl;

            //calc the min distance
            double minDist = DistUtil::minDistBinarySweries(node->getFileName(), queryTs);
            cout<<"minDist2node = " << minDist<<endl;


            levels[c - 1] = node->level;
            lowBoundErrRatios[c - 1] = (minDist - lowBound) / (minDist > 0 ? minDist : 0.1);
            lowBoundAvgErrRatios[c - 1] = (minDist - lowBoundByAvg) / (minDist > 0 ? minDist : 0.1);
            proneRatios[c - 1] = node->getSize() * 1.0 / totalTsCount;
//            approxErrRatios[c-1] = (minDist2node - bruteForceDist)/(bruteForceDist>0?bruteForceDist:0.1);
        }
        timeSeriesReader.close();

        cout<<"*********** statistics for approximate search_in_batch **********"<<endl;
        cout<<"avg(levels) = " << CalcUtil::avg(levels)<<endl;
        cout<<"avg(lowBoundErrRatios) = " << CalcUtil::avg(lowBoundErrRatios)<<endl;
        cout<<"avg(lowBoundAvgErrRatios) = " << CalcUtil::avg(lowBoundAvgErrRatios)<<endl;
        cout<<"avg(proneRatios) = " << CalcUtil::avg(proneRatios)<<endl;
//        System.out.println("avg(approxErrRatios) = " + CalcUtil.avg(approxErrRatios));
        MYNode::release_memory(newRoot);
    }

    static void approximateSearch(MYNode* newRoot, string searchFileName)  {
            BinaryTimeSeriesReader timeSeriesReader = BinaryTimeSeriesReader(searchFileName, global_ts_count, global_ts_length);
            timeSeriesReader.open();
            while (timeSeriesReader.hasNext()) {
                vector<double> queryTs = timeSeriesReader.next();
                MYNode* node = newRoot->approximateSearch(queryTs);
                cout<<"node.level = " << node->level<<endl;
                cout << "node.current_node_size = " << node->current_node_size << endl;
                //calc the min distance
                double minDist = DistUtil::minDist(node->getFileName(), queryTs);
                cout<<"minDist2node = " << minDist<<endl;

//            System.out.println("******************************");
            }
            timeSeriesReader.close();
    }
};
#endif //MAIN_CPP_INDEXAPPROXSEARCHER_H
