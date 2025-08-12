#include "../IO.h"
#include "../globals.h"
#ifndef MAIN_CPP_FILEBUFFER_H
#define MAIN_CPP_FILEBUFFER_H 

/**
 * Created with IntelliJ IDEA.
 * User: wangyang
 * Date: 13-3-17
 * Time: 下午5:14
 * To change this template use File | Settings | File Templates.
 */

class FileBufferManager;

class FileBuffer {//implements Comparable
public:
    string fileName;
    //vector<vector<double>>bufferedList;//List<double[]> bufferedList = new ArrayList<double[]>();
    vector<double> newbufferedList;
    bool inDisk = false;
    int diskCount = 0;

    int getBufferCount() {
        //return bufferedList.size();
        return newbufferedList.size() / global_ts_length;
    }

    FileBufferManager* fileBufferManager;
    FileBuffer(FileBufferManager* fileBufferManager) {
        this->fileBufferManager = fileBufferManager;
        this->newbufferedList=vector<double>(RESERVED_VECTOR_SIZE);
        this->newbufferedList.clear();

    }

    //
    void getAllTimeSeries(vector<vector<double>>& ret) ;


    void flush_buffer_to_disk() ;

    void deleteFile();

    int getTotalCount() {
        return diskCount + getBufferCount();
    }

    //这意味着将更大的node先flush到磁盘上
    double priority() {
        return getBufferCount();
    }



    static bool cpp_compare (FileBuffer* i, FileBuffer* j){ //按照prrority 进行降序排序的函数,目前优先级函数的含义相当于是buffer对内存的占用量
        return (i->priority()>j->priority());
    }
};


class FileBufferManager {
public:
    long long MAXBufferedSeriesCount = 0; //
    int tsLength;
    int ioWrite = 0;
    int ioRead = 0;
    int ioDelete = 0;
    long long currentSeriesCount = 0;
    long batchRemoveSizeSeriesCount= 0;

    map<string,FileBuffer*> fileMap= map<string,FileBuffer*>();  //每次把 File buffer 移除的时候都需要释放缓存
    static FileBufferManager fileBufferManager; //todo 为啥不报错？

    void addCount(long count) {
        currentSeriesCount = currentSeriesCount + count;
    }

    void removeCount(long count) {
        currentSeriesCount = currentSeriesCount - count;
    }

    FileBuffer* createFileBuffer() {
        FileBuffer* fileBuffer = new FileBuffer(this);
        return fileBuffer;
    }

    void setBuffereSize(double maxBufferedInByte) {
        MAXBufferedSeriesCount = round(maxBufferedInByte / (sizeof(double))) / global_ts_length;
        batchRemoveSizeSeriesCount = MAXBufferedSeriesCount / 100;
        cout << "MAXBufferedSeriesCount = " << MAXBufferedSeriesCount << endl;
        cout << "batchRemoveSizeSeriesCount = " << batchRemoveSizeSeriesCount << endl;
    }


    FileBuffer* getFileBuffer(string fileName)  {
        auto iter=fileMap.find(fileName);
        if (fileMap.end()==iter) {                    //node的 数据没有在内存中找到
            if (currentSeriesCount >= MAXBufferedSeriesCount) {                          //如果总数据太大就直接LRU驱逐
                cout << F::Date() + "batch remove ! " << batchRemoveSizeSeriesCount << endl;
                long toSize = MAXBufferedSeriesCount - batchRemoveSizeSeriesCount;
                vector<FileBuffer*> list = vector<FileBuffer*>();

                list.reserve(fileMap.size());
                for(auto elem : fileMap){
                    list.emplace_back(elem.second);
                }



                sort(list.begin(),list.end(),FileBuffer::cpp_compare); //按照优先值大小进行降序排列
                int idx = 0;
                int bufferCount = list.at(idx)->getBufferCount();
                cout<<"bufferCount = " << bufferCount<<endl;
                while (currentSeriesCount > toSize) {
                    FileBuffer* fileBuffer = list.at(idx);
                    fileBuffer->flush_buffer_to_disk();
                    idx++;
                }
                cout<< F::Date() + "idx: " << idx << endl;
                bufferCount = list.at(idx)->getBufferCount();
                cout<<"bufferCount = " << bufferCount<<endl;
            }

            FileBuffer* fileBuffer = createFileBuffer();
            fileBuffer->fileName = fileName;
            fileMap.insert(pair<string,FileBuffer*>(fileName, fileBuffer));
            return fileBuffer;
        } else{
            return iter->second;
        }

    }

    void saveAllToDisk() {//throws IOException
        cout<<"FileBufferManager.saveAllToDisk"<<endl;
        for(auto elem : fileMap)
            elem.second->flush_buffer_to_disk();
    }

    static FileBufferManager* getInstance() {
        return &fileBufferManager;
    }


    void ReleaseAllMemory(){
        My_timer local_timer;
        local_timer.resume();
        cout<<"FileBufferManager.ReleaseAllMemory"<<endl;
        for(auto elem : fileMap){
            delete elem.second;
        }
        fileMap.clear();
        local_timer.suspend();
        cout<<"ReleaseAllMemory of file buffer costs:"<<local_timer.getTime()<<"s"<<endl;
    }

    void DeleteFile(string fileName) {
        FileBuffer* fileBuffer = fileMap.at(fileName);
        fileBuffer->deleteFile();
        fileMap.erase(fileName);
        delete fileBuffer;
    }

    //清空所有动态申请的内存
    ~FileBufferManager(){

    }
};

void convert_1d_to_2d(vector<vector<double>>& d2_empty, vector<double>& d1, int series_length){
    if (d1.size()%series_length!=0){
        cerr<<"the size of 1D array cannot be diveed by the series length"<<endl;
        exit(4);
    }
    int count=d1.size()/series_length;
    d2_empty=vector<vector<double>>(count,vector<double>(series_length));
    for (int i=0;i<count;i++){
        std::copy(&(d1[i*series_length]), &(d1[i*series_length]) + series_length, &(d2_empty[i][0]));
    }

}


void FileBuffer::getAllTimeSeries(vector<vector<double>>& ret )  {
    if (diskCount > 0) {
        fileBufferManager->ioRead++;
        MY_BASIC_FILE file= MY_BASIC_FILE(fileName);
        file.open_in();
        ret=vector<vector<double>>(diskCount,vector<double>(fileBufferManager->tsLength));
        file.read(ret);
        file.safe_close();
        vector<vector<double>> tmp;
        convert_1d_to_2d(tmp, this->newbufferedList, global_ts_length);
        ret.insert(ret.end(),tmp.begin(),tmp.end());//ret.addAll(bufferedList); //test

    }

    convert_1d_to_2d(ret, this->newbufferedList, global_ts_length);
}

//jiang将 bufferedList 写入文件
void FileBuffer::flush_buffer_to_disk()  {//throws IOException
    if (getBufferCount() <=0) {return;}
    MY_BASIC_FILE file= MY_BASIC_FILE(fileName);
    file.open_bin_append();
    file.write(this->newbufferedList);
    file.safe_close();

    fileBufferManager->ioWrite++;
    fileBufferManager->removeCount(newbufferedList.size() / global_ts_length );
    diskCount = diskCount + newbufferedList.size() / global_ts_length ;
    newbufferedList.resize(RESERVED_VECTOR_SIZE);    newbufferedList.shrink_to_fit();    newbufferedList.clear();
    inDisk = true;
}

void FileBuffer::deleteFile() { //物理上消灭一个文件
    if (inDisk) {
        remove(fileName.c_str());//new File(fileName).delete();
        fileBufferManager->ioDelete++;
    }
    //remove the ts  and adjust the saxBufferManager buffer importance
    if (getBufferCount() > 0) {
        fileBufferManager->removeCount(newbufferedList.size() / global_ts_length );
    }
}

FileBufferManager FileBufferManager::fileBufferManager=FileBufferManager();
#endif //MAIN_CPP_FILEBUFFER_H
