//
// Created by admin on 2022/9/10. 
//

#include "../globals.h"
#include "./MYNode.h"
#include "../Util/TimeSeriesAndDistUtil.h"
#include "./DistTools.h"


#ifndef MAIN_CPP_INDEXEXACTSEARCHER_H
#define MAIN_CPP_INDEXEXACTSEARCHER_H



/**
 * Created by IntelliJ IDEA.
 * User: ZhuShengqi
 * Date: 11-7-18
 * Time: 下午10:18
 * To change this template use File | Settings | File Templates.
 */

class IndexExactSearcher {
public:
    static int calcDistCount;
    static int leafCount;
    static My_timer searchTotalTime;
    static My_timer searchIOTime;
    static My_timer searchApproTime;

    //classic exactFile
    static void mainexec(vector<string> args) {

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

    static void search_in_batch(string searchFileName, string indexPath) {
        string resultFileString = indexPath + ".search_in_batch.log.txt";

        calcDistCount = 0;
        leafCount = 0;

        MY_BASIC_FILE pw = MY_BASIC_FILE(resultFileString);
        pw.open_ascii_append();

        //反序列化内存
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

        BinaryTimeSeriesReader timeSeriesReader = BinaryTimeSeriesReader(searchFileName, global_query_count, tsLength);
        timeSeriesReader.open();
        int c = 0;

        //开始逐条查询
        while (timeSeriesReader.hasNext()&& timeSeriesReader.ts_read <= global_query_count) {
            c++;
            cout <<F::Date()+ "************   " + to_string(c) << "   ******************"<< endl;
            pw.println("************   " + to_string(c) + "   ******************" + F::Date());
            vector<double> queryTs = timeSeriesReader.next();
searchTotalTime.resume(); //只计量这个函数的时间
            MYNode *result_node = exactSearchTree(queryTs, newRoot_real);
searchTotalTime.suspend();
            cout << "result_node.level = " + to_string(result_node->level) << endl;
            cout << "result_node.current_node_size = " + to_string(result_node->current_node_size) << endl;
            leafCounts[c - 1] = leafCount;
            proneRatios[c - 1] = (1 - calcDistCount * 1.0 / totalTsCount); //不需要被读取和计算距离的节点数量
            cout << "leafCount = " + to_string(leafCount) << endl;          pw.println("leafCount = " + to_string(leafCount));
            cout << "calcDistCount = " + to_string(calcDistCount) << endl;  pw.println("calcDistCount = " + to_string(calcDistCount));
            cout << "proneRatios[c-1] = " << proneRatios[c - 1] << endl;    pw.println("proneRatios[c-1] = " + to_string(proneRatios[c - 1]));
        }
        timeSeriesReader.close();

        searchTotalTime.suspend();
        searchIOTime.suspend();
        searchApproTime.suspend();

        cout << "*********** statistics for exact search_in_batch **********" << endl;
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
        long locationTime = (searchTotalTime.getTime() - searchIOTime.getTime()) ;
        pw.println("ExactSearch LocationTime = " + to_string(locationTime) + "s");
        cout << "ExactSearch LocationTime = " << locationTime << "s" << endl;
        pw.safe_close();
        MYNode::release_memory(newRoot_real);
    }


//从以root 为根的节点搜索……
    static MYNode *exactSearchTree(vector<double> &queryTs, MYNode *root) {
        leafCount = 0;
        calcDistCount = 0;

        //最优解初始化
searchApproTime.resume();
        MYNode *approxNode = findNearestNode(queryTs, root); //先通过近似搜索选择一个好结果
searchApproTime.suspend();
        PqItem bsfAnswer = PqItem();
searchIOTime.resume();
        vector<vector<double>> tss; TimeSeriesFileUtil::readSeriesFromBinaryFileAtOnce(approxNode->getFileName(),queryTs.size(),tss);
searchIOTime.suspend();

        //访问最近的节点
        bsfAnswer.node = approxNode;
        bsfAnswer.dist = DistUtil::minDist_series(tss, queryTs);
        leafCount++;
        calcDistCount += bsfAnswer.node->getSize();
        cout << "approxbsf.node = " + bsfAnswer.node->getFileName()  << "\t approxbsf.dist = " << bsfAnswer.dist << endl;

        //使用优先队列，由根节点向下搜索
        priority_queue<PqItem, vector<PqItem>, DistComparator> pq;

        //优先队列由根节点向下搜索
        PqItem tempItem = PqItem();
        tempItem.node = root;
        tempItem.dist = DistTools::minDist2node(root, queryTs); //check!!!
        pq.push(tempItem);

        //优先队列玩法
        PqItem minPqItem;
        while (!pq.empty()) {
            minPqItem = pq.top();
            pq.pop();
            if (minPqItem.dist >= bsfAnswer.dist) break; //这个dist 是根据index计算出来的
            if (minPqItem.node->isTerminal()) { //叶子节点，只能直接计算了
                leafCount++;
                calcDistCount += minPqItem.node->getSize();


                //磁盘读
                searchIOTime.resume();
                string fileName = minPqItem.node->getFileName();
                vector<vector<double>> tss; TimeSeriesFileUtil::readSeriesFromBinaryFileAtOnce(fileName,queryTs.size(),tss);
                searchIOTime.suspend();

                //CPU 计算
                minPqItem.dist = DistUtil::minDist_series(tss, queryTs);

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
        cout << "exact  node = " + bsfAnswer.node->getFileName()  << "\t\texact dist = " << bsfAnswer.dist<< endl;
        tree_min_dist.emplace_back(bsfAnswer.dist );
        cout << "calcDistCount = " + to_string(calcDistCount) << "\ttotoal time = " << searchTotalTime.getTime() << endl;
        return bsfAnswer.node;
    }
};

int    IndexExactSearcher::calcDistCount=0;
int    IndexExactSearcher::leafCount=0;
My_timer IndexExactSearcher::searchIOTime=My_timer(); //搜索时候=读取内存节点的时间+读取叶子节点的时间
My_timer IndexExactSearcher::searchTotalTime=My_timer(); //读取内存节点的时间+每个query的时间之和
My_timer IndexExactSearcher::searchApproTime=My_timer(); //仅包含近似求解的时间


#endif //MAIN_CPP_INDEXEXACTSEARCHER_H
