//
// Created by admin on 2022/9/9. 
//
#include "../globals.h"
#include "./MYNode.h"
#include "./FileBuffer.h"
#include "../Util/TimeSeriesAndDistUtil.h"

#ifndef MAIN_CPP_INDEXBULIDER_H
#define MAIN_CPP_INDEXBULIDER_H


/**
 * usage: IndexBuilder data\Series_64_1000000.z.txt 100 4
 *
 * @param args
 * @throws java.io.IOException
 * @throws ClassNotFoundException
 */
class IndexBuilder {
public:
    static void mainexec(vector<string> args){


        string fileName = "";
        if (args.size() > 0){
            fileName = args.at(0);
        }

        //threshold
        int threshold = 0;
        if (args.size() > 1) {
            threshold = atoi(args.at(1).c_str());
        }

        //segmentSize start from 1
        int initSegmentSize = 1;
        if (args.size() > 2) {
            initSegmentSize = atoi(args.at(2).c_str());
        }

        int maxTsCount = -1;
        if (args.size() > 3) {
            maxTsCount = atoi(args.at(3).c_str());
        }
        cout<<"maxTsCount = "<< maxTsCount<<endl;

        string indexPath;
        if (args.size() > 4) {
            indexPath = args.at(4);
        }
        cout<<"indexPath = " << indexPath<<endl;


        cout<<"bufferedMemorySize = " << BUFFER_MEM/1024/1024<<"MB"<<endl;
        buildIndex(fileName, indexPath, threshold, initSegmentSize, BUFFER_MEM, maxTsCount);
        cout<<"Finished!!!"<<endl;
        return;
    }

    static void buildIndex(string fileName, int threshold, int initSegmentSize, double bufferedMemorySize){
        buildIndex(fileName, "", threshold, initSegmentSize, bufferedMemorySize, -1);
        return;
    }


    static MYNode* CZM_in_memory_bulid_index(vector<vector<double>>& data2D, int threshold, MYNode* old_node, bool flag_use_original_seg){

        int tsLength = global_ts_length;
        int initSegmentSize=8;

        //建立新的根节点
        MYNode* root = new MYNode(indexPath, threshold);
        vector<short> points;   calcPoints(tsLength, initSegmentSize,points); //简单的均匀划分


       if (flag_use_original_seg){
           root->nodeSplitPoints=old_node->nodeSplitPoints;
           root->nodeSegmentSketches=old_node->nodeSegmentSketches;
           root->hsNodePoints=old_node->hsNodePoints;
           root->hsNodeSegmentSketches=old_node->hsNodeSegmentSketches;
       } else{
           root->initSegments(points);
       }

        /*

*/

        for (int i = 0; i < root->nodeSplitPoints.size(); i++) {
            root->nodeSegmentSketches.at(i)=NodeSegmentSketch();
        }
        for (int i = 0; i < root->hsNodeSegmentSketches.size(); i++) {
            root->hsNodeSegmentSketches.at(i)=NodeSegmentSketch();
        }


        if (global_list.size()==root->ID) {
            global_list.emplace_back(vector<vector<double>>());
        }


        for (int i=0;i<data2D.size();i++){
            root->CZM_insert(data2D.at(i));
        }


        //MYNode::release_memory(root);

        return root;
    }

    //initSegmentSize 是初始大小
    //此函数计时
    static void buildIndex(string fileName, string indexPath, int threshold, int initSegmentSize, double bufferedMemorySize, int maxTsCount){

        int tsLength = global_ts_length;
        FileBufferManager::getInstance()->tsLength = tsLength;
        FileBufferManager::getInstance()->setBuffereSize(bufferedMemorySize);
        SAXBufferManager::getInstance()->setBuffereSize(bufferedMemorySize);









/*
  My_timer ti;
 * FileBufferManager* fileBufferManager2 = FileBufferManager::getInstance();
vector<double> t=vector<double>(256,1);
    ti.resume();
    for (int j=0;j<1000;j++){
        for (int i=0;i<18000;i++){
            FileBuffer* fileBuffer = fileBufferManager2->getFileBuffer(to_string(i));
            fileBuffer->bufferedList.emplace_back(t);
        }
    }

    ti.suspend();
*/
/*
ti.resume();


    for (int i=0;i<18000;i++){
        FileBuffer* fileBuffer = fileBufferManager2->getFileBuffer(to_string(i));
        fileBuffer->bufferedList.emplace_back(t);
        fileBuffer->bufferedList.at(0).reserve(20480);
    }

for (int j=0;j<1000;j++){
    for (int i=0;i<18000;i++){
        FileBuffer* fileBuffer = fileBufferManager2->getFileBuffer(to_string(i));
        fileBuffer->bufferedList.at(0).insert(fileBuffer->bufferedList.at(0).end(),t.begin(),t.end());
    }
}
ti.suspend();



cout<<ti.getTime()<<endl;


fileBufferManager2->ReleaseAllMemory();







cout<<fileBufferManager2->ioDelete<<endl;
exit(0);
*/



        //处理文件路径问题
        if (!indexPath.compare("") ){
            indexPath = fileName;
        }

        if(indexPath.at(indexPath.length()-1)!=File_Separator){
            indexPath+=File_Separator;
        }
        cout<<"indexPath = " << indexPath<<endl;
        string resultFile = indexPath + "_result.txt";
        MY_BASIC_FILE pw = MY_BASIC_FILE(resultFile);
        pw.open_ascii_append();

        pw.println("start at: " + F::Date());
        MY_BASIC_FILE file=MY_BASIC_FILE(indexPath);
        if (file.exists()) {
            pw.println("indexPath: " + indexPath + " exists! cleaning...");
            cout<<"indexPath: " + indexPath + " exists! cleaning..."<<endl;
            file.safe_delete();
        } else { }//

        //输出信息
        pw.println("fileName = " + fileName+ "\ttsLength = " + to_string(tsLength)+"\tthreshold = " + to_string(threshold)+ "\tindexPath = " + indexPath+"\tinitSegmentSize = " + to_string(initSegmentSize));


My_timer total=My_timer();
My_timer local;
total.resume();

        //建立新的根节点
        MYNode* root = new MYNode(indexPath, threshold);
        vector<short> points;   calcPoints(tsLength, initSegmentSize,points); //简单的均匀划分
        root->initSegments(points);
        root->base_set_size=1000; //根节点不会是叶子节点


        //使用 timeSeriesReader建树并插入所有序列
        BinaryTimeSeriesReader timeSeriesReader =  BinaryTimeSeriesReader(fileName, global_ts_count, tsLength);
        timeSeriesReader.open();
        vector<double> ts;
        int reportPoint= global_ts_count / 10;
        while (timeSeriesReader.ts_read < global_ts_count) {
            timeSeriesReader.next(ts);

            root->insert(ts);
            if (timeSeriesReader.ts_read % (reportPoint) == 0){
                cout<< F::Date() + " importance = " << timeSeriesReader.ts_read<<";" <<" " <<ts.at(0)<< "   DEBUG"<<endl;
            }
        }
        timeSeriesReader.close();
        FileBufferManager* fileBufferManager=FileBufferManager::getInstance();


        //将所有ts写入磁盘，其实没啥意义file buffer本身还在，理论上插入之后还可以继续读写

local.clear();local.resume();
        FileBufferManager::getInstance()->saveAllToDisk();
        SAXBufferManager::getInstance()->saveAllToDisk();
local.suspend(); cout << "flush all leaves to disk costs:" << local.getTime() << "s" << endl;  local.clear();

        //索引导出到外存
        string indexFileName = indexPath  + "treeRoot.index";
        pw.println("Dumping index fileName..." + indexFileName);
        cout<<"Dumping index fileName..." + indexFileName<<endl;


        root->saveTo(indexFileName);
        root->saveToBinary(indexFileName+".bin");
        fileBufferManager->ReleaseAllMemory();
        SAXBufferManager::getInstance()->ReleaseAllMemory();

total.suspend();       cout<<"Build Index cost:"<<total.getTime()<<"s"<<endl;  total.clear();

        //从外存装载回索引
        pw.println("Test reading index file:" + indexFileName);
        MY_BASIC_FILE indexFile=MY_BASIC_FILE(indexFileName+".bin");
        pw.println("IndexFile Size = " + to_string(indexFile.file_size_in_Byte() / 1048576) + "M");

        //MYNode* newRoot2 = MYNode::loadFrom(indexFileName);
        MYNode* newRoot=MYNode::loadFromBinary(indexFileName + ".bin", indexPath);


        //to XML
        if (false){
            if(true){
                MY_MXL xml;
                root->toXml(xml);
                xml.write("_1");
            }

            if(true){
                MY_MXL xml2;
                newRoot->toXml(xml2);
                xml2.write("_2");
            }

        }


        //打印整棵树
        TreeInfo tInfo = newRoot->printTreeInfo();
        pw.println("TotalNodeCount = " + to_string(tInfo.getTotalCount()));
        pw.println("TotalTimeSeriesCount = " + to_string(tInfo.getTsCount()));
        pw.println("EmptyTerminalNodeCount = " + to_string(tInfo.getEmptyNodeCount()));
        pw.println("noneEmptyTerminalNodeCount = " + to_string(tInfo.getNoneEmptyNodeCount()));
        pw.println("avgPerNode = " + to_string(tInfo.getAvgPerNode()));
        pw.println("avgLevel = " + to_string(tInfo.getAvgLevel()));

        cout<<"FileBufferManager.getInstance().ioRead = " << FileBufferManager::getInstance()->ioRead<<endl;
        cout<<"FileBufferManager.getInstance().ioWrite = " << FileBufferManager::getInstance()->ioWrite<<endl;
        cout<<"FileBufferManager.getInstance().ioDelete = " << FileBufferManager::getInstance()->ioDelete<<endl;
        pw.println("FileBufferManager.getInstance().ioRead = " + to_string( FileBufferManager::getInstance()->ioRead));
        pw.println("FileBufferManager.getInstance().ioWrite = " + to_string(FileBufferManager::getInstance()->ioWrite));
        pw.println("FileBufferManager.getInstance().ioDelete = " + to_string(FileBufferManager::getInstance()->ioDelete));
        pw.println("Build the index successfully!!! at:" + F::Date());
        pw.safe_close();

        MYNode::release_memory(root);
        MYNode::release_memory(newRoot);
        return;
    }

    static void calcPoints(int tsLength, int segmentSize, vector<short>& points) {
        int avgLegnth = tsLength / segmentSize;
         points = vector<short>(segmentSize);
        for (int i = 0; i < points.size(); i++) {
            points[i] = (short) ((i + 1) * avgLegnth);
        }

        //set the last one
        points[points.size() - 1] = (short) tsLength;

    }
};




#endif //MAIN_CPP_INDEXBULIDER_H
