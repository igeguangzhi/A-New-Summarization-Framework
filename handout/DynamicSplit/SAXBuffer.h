//
// Created by admin on 2022/10/9.
//
#include "../IO.h"
#include "../globals.h" 
#ifndef MAIN_CPP_SAXBUFFER_H
#define MAIN_CPP_SAXBUFFER_H

class SAXBufferManager;



class SAXBuffer {
public:
    string fileName;
    vector<vector<sax_type>> newbufferedList;
    bool inDisk = false;
    int total_current_leafs = 0;
    int accessed_count=0;
    int succeed_count=0;


    SAXBufferManager* saxBufferManager;
    SAXBuffer(SAXBufferManager* saxBufferManager) {
        this->saxBufferManager = saxBufferManager;
    }

    ~SAXBuffer(){

    }

    void get_all_by_meargeing(vector<vector<sax_type>>& ret );

    void get_all_sax_list_from_disk(vector<vector<sax_type>>& ret_sax, int total_leafs) ;

    //do append_to_buffer flush_all_to_disk
    void flush_all_to_disk() ;

    void deleteFile();


    //这意味着将更大的node先flush到磁盘上
    double priority() {
        return this->newbufferedList.size();
    }

    static bool cpp_compare (SAXBuffer* i, SAXBuffer* j){ //按照prrority 进行降序排序的函数,目前优先级函数的含义相当于是buffer对内存的占用量
        return (i->priority()>j->priority());
    }

    void load_all_sax_list_at_once_query_only(int total_leaves);
};


class SAXBufferManager {
public:
    long long MAXBufferedSeriesCount = 0; //
    int tsLength;
    int ioWrite = 0;
    int ioRead = 0;
    int ioDelete = 0;
    long long currentSeriesCount = 0;
    long batchRemoveSizeSeriesCount= 0;

    map<string,SAXBuffer*> fileMap= map<string,SAXBuffer*>();  //每次把 File buffer 移除的时候都需要释放缓存
    static SAXBufferManager saxBufferManager; //todo 为啥不报错？

    void addCount(long count) {
        currentSeriesCount = currentSeriesCount + count;
    }

    void removeCount(long count) {
        currentSeriesCount = currentSeriesCount - count;
    }

    SAXBuffer* createSAXBuffer() {
        SAXBuffer* saxBuffer = new SAXBuffer(this);
        return saxBuffer;
    }

    void setBuffereSize(double maxBufferedInByte) {
        MAXBufferedSeriesCount = round(maxBufferedInByte / (sizeof(double))) / global_ts_length;
        batchRemoveSizeSeriesCount = MAXBufferedSeriesCount / 100;
        cout << "MAXBufferedSeriesCount = " << MAXBufferedSeriesCount << endl;
        cout << "batchRemoveSizeSeriesCount = " << batchRemoveSizeSeriesCount << endl;
    }

    //返回对应于文件名的buffer，如果太大就直接LRU驱逐
    SAXBuffer* getSAXBuffer(string fileName)  {
        auto iter=fileMap.find(fileName);
        if (fileMap.end()==iter) {                    //node的 数据没有在内存中找到
            if (currentSeriesCount >= MAXBufferedSeriesCount) {                          //如果总数据太大就直接LRU驱逐

                cout<<"DEBUG the sax always in the memory"<<endl;
                exit(4);

                cout << F::Date() + "batch remove ! " << batchRemoveSizeSeriesCount << endl;
                long toSize = MAXBufferedSeriesCount - batchRemoveSizeSeriesCount;
                vector<SAXBuffer*> list = vector<SAXBuffer*>();

                list.reserve(fileMap.size());
                for(auto elem : fileMap){
                    list.emplace_back(elem.second);
                }


                //Collections.sort(list); //todo check  It is used to sort the elements present in the specified list of Collection in ascending order
                sort(list.begin(),list.end(),SAXBuffer::cpp_compare); //按照优先值大小进行降序排列
                int idx = 0;
                int bufferCount = list.at(idx)->newbufferedList.size();
                cout<<"bufferCount = " << bufferCount<<endl;
                while (currentSeriesCount > toSize) {
                    SAXBuffer* saxBuffer = list.at(idx);
                    saxBuffer->flush_all_to_disk();
                    idx++;
                }
                cout<< F::Date() + "idx: " << idx << endl;
                bufferCount = list.at(idx)->newbufferedList.size();
                cout<<"bufferCount = " << bufferCount<<endl;
            }
            //有了足够空间之后，直接将新的数据拿出来
            SAXBuffer* saxBuffer = createSAXBuffer();
            saxBuffer->fileName = fileName;
            fileMap.insert(pair<string,SAXBuffer*>(fileName, saxBuffer));
            return saxBuffer;
        } else{
            return iter->second;
        }

    }

    void saveAllToDisk() {//throws IOException
        cout<<"SAXBufferManager.saveAllToDisk"<<endl;
        for(auto elem : fileMap)
            elem.second->flush_all_to_disk();
    }

    static SAXBufferManager* getInstance() {
        return &saxBufferManager;
    }

    //因为c++ 本身的内存管理机制，需要将所有的SAXBuffer 申请的内存释放
    void ReleaseAllMemory(){
        My_timer local_timer;
        local_timer.resume();
        //print_buffer_usage();

        cout<<"SAXBufferManager.ReleaseAllMemory"<<endl;
        for(auto elem : fileMap){
           // cout<<elem.second->fileName<<endl;
            delete elem.second;
        }

        fileMap.clear();

        local_timer.suspend();
        cout<<"ReleaseAllMemory of file buffer costs:"<<local_timer.getTime()<<"s"<<endl;
    }

    void print_buffer_usage(){

        cout<<" buffer usage sax_buffer importance: "<<fileMap.size()<<endl;
        int not_success_count=0; //没有成功的计数方法
        for(auto elem : fileMap){
            if (elem.second->accessed_count==0){
                cout<< elem.second->fileName<<" accessed importance: "<<elem.second->accessed_count<<" success importance: "<<elem.second->succeed_count<<endl;
            }
            // cout<<elem.second->fileName<<endl;
            //cout<< elem.second->fileName<<" accessed importance: "<<elem.second->accessed_count<<" success importance: "<<elem.second->succeed_count<<endl;
        }
    }

    void DeleteFile(string fileName) { //因节点分裂而删除 buffer 还有数据文件, 这时唯一能够删除一个 buffer 实例的部分
        SAXBuffer* saxBuffer = fileMap.at(fileName);
        saxBuffer->deleteFile();
        fileMap.erase(fileName);
        delete saxBuffer;
    }

    //清空所有动态申请的内存
    ~SAXBufferManager(){

    }
};



//从磁盘中全部读出该节点的所有sax数据
//都区全部的序列，注意此时每个node的序列存储是 global_ts_cont_per_node_threashold * global_sax_length
//父亲节点只有total_leaves个叶节点经过了注册
void SAXBuffer::get_all_sax_list_from_disk(vector<vector<sax_type>>& ret_sax, int total_leaves )  {
    saxBufferManager->ioRead++;
    MY_BASIC_FILE file= MY_BASIC_FILE(fileName);//todo file name 的问题
    file.open_in();
    ret_sax=vector<vector<sax_type>>(total_leaves, vector<sax_type>(global_ts_cont_per_node_threashold * global_sax_length));
    file.read(ret_sax);
    file.safe_close();
}



//从磁盘中读取至缓存 haha……将直接覆盖现有的所有未保存到缓存的数据
void SAXBuffer::load_all_sax_list_at_once_query_only(int total_leaves){
    this->get_all_sax_list_from_disk(newbufferedList,total_leaves);
}



//load ts from disk;, 无论如何都有一次赋值过程了
//total_current_leafs 建树阶段专用的方法，只有这里面 total_current_leafs才有用
void SAXBuffer::get_all_by_meargeing(vector<vector<sax_type>>& ret ){

    //cout<<" function SAXBuffer::get_all_by_meargeing not finished! "<<endl;
    //exit(4);
   // if (total_current_leafs > 0) {
    //    get_all_sax_list_from_disk(ret,total_current_leafs);
   // }

    // 合并两个列表
    ret= this->newbufferedList;
    //cout<<"debug: this fucntion is not finished yet"<<endl;

}


//bufferedList 写入文件
void SAXBuffer::flush_all_to_disk()  {//throws IOException

    //填充，使得长度成为固定值
    for (int i=0;i<this->newbufferedList.size();i++){
        this->newbufferedList.at(i).resize(global_ts_cont_per_node_threashold * global_sax_length, 0);//todo check
    }

    MY_BASIC_FILE file= MY_BASIC_FILE(fileName);
    file.open_bin_append();
    file.write2DSAX(this->newbufferedList);
    file.safe_close();

    saxBufferManager->ioWrite++;
    //remove the ts  and adjust the saxBufferManager buffer importance
    saxBufferManager->removeCount(newbufferedList.size() / global_ts_length );
    //update_sketch_std total_current_leafs
    total_current_leafs = total_current_leafs + newbufferedList.size() / global_ts_length ;
    //每次flush 之后 buffer 仅仅保留  RESERVED_VECTOR_SIZE 个大小的内存占用
    newbufferedList.resize(RESERVED_VECTOR_SIZE);    newbufferedList.shrink_to_fit();    newbufferedList.clear();
    inDisk = true;
}

void SAXBuffer::deleteFile() { //物理上消灭一个文件
    if (inDisk) {
        remove(fileName.c_str());//new File(fileName).delete();
        saxBufferManager->ioDelete++;
    }
    //remove the ts  and adjust the saxBufferManager buffer importance
    saxBufferManager->removeCount(newbufferedList.size() );

}

SAXBufferManager SAXBufferManager::saxBufferManager=SAXBufferManager();


#endif //MAIN_CPP_SAXBUFFER_H
