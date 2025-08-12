//
// Created by admin on 2024/9/15.
//
#include "../globals.h"
#ifndef MAIN_CPP_DISTUTIL_H
#define MAIN_CPP_DISTUTIL_H

class BinaryTimeSeriesReader{
public:
    string fileName;
    string line;
    MY_BASIC_FILE dataFile;
    vector<vector<double>> buffer; //因为数据本身是被顺序读取
    long long ts_count;
    long long ts_read=0;
    int block_size=1024*1024/sizeof(ts_type); //byte
    int time_sereis_length;
    int local_count=BIG_INT;
    int ts_per_block=0;


    //从文件中指定装载的数据块
    void load_block(){
        if(ts_read+block_size/time_sereis_length<=ts_count){
            dataFile.read(buffer);
        } else{
            D(cout<<"DEBUG: BinaryTimeSeriesReader reading the final block of file"<<endl);
            buffer=vector<vector<double>>(ts_count-ts_read,vector<double>(time_sereis_length));
            dataFile.read(buffer);
        }

    }


    BinaryTimeSeriesReader(string fileName, long long ts_count, int time_sereis_length)  { //最多只读取ts_count 条数据
        //this->dataFile=MY_BASIC_FILE(fileName);
        this->fileName = fileName;
        this->ts_count=ts_count;
        this->time_sereis_length=time_sereis_length;
        ts_per_block=block_size/time_sereis_length;
        buffer=vector<vector<double>>(ts_per_block,vector<double>(time_sereis_length));
        this->dataFile=MY_BASIC_FILE(fileName);

    }

    bool hasNext() { //throws IOException
        if (ts_read<ts_count) {
            return true;
        } else{
            return false;
        }
    }


    vector<double> next() {
        if (local_count>=ts_per_block){
            load_block();
            local_count=0;
        }
        local_count++; //0~ts_per_block-1
        ts_read++; //1~n
        return buffer.at(local_count-1);
    }

    void next(vector<double>& ret) {
        if (local_count>=ts_per_block){
            load_block();
            local_count=0;
        }
        ret= buffer.at(local_count);
        local_count++; //0~ts_per_block-1
        ts_read++; //1~n
    }

    void open()  { //throws FileNotFoundException
        dataFile.open_in();
    }

    void close()  {//throws IOException
        dataFile.safe_close();
    }


};

/*
class TimeSeriesReader {
public:
    BufferedReader bfr;
    string fileName;
    string line;

    string getFileName() {
        return fileName;
    }

    TimeSeriesReader(string fileName) {
        this->fileName = fileName;
    }

    bool hasNext() { //throws IOException
        line = bfr.readLine();
        return (line != null && line.trim().length() > 0);
    }



    static vector<double> readFromString(string str) {
        vector<string> strings = F::splitStr(str,string("\n"));    //static const string SEPARATOR = " |\t|\n"; //todo check

        vector<double >ret = vector<double>(strings.current_node_size());

        for (int i = 0; i < ret.current_node_size(); i++) {
            string s = strings[i];
            if (s.length() > 0)
                ret[i] = atof(s.c_str());
        }
        return ret;
    }

    vector<double> next() {
        return readFromString(line);
    }

    void open()  { //throws FileNotFoundException
        bfr = new BufferedReader(new FileReader(new File(fileName)));
    }

    void close()  {//throws IOException
        bfr.close();
    }
};
*/

class TimeSeriesFileUtil {

public:
    static void  readSeriesFromFile(string fileName,int timeSeriesCount,int timeSeriesLength,vector<vector<double>>& ret)  {//throws IOException  static double[][] readSeriesFromFile(string fileName)

        ret = vector<vector<double>>(timeSeriesCount,vector<double>(timeSeriesLength));
        BinaryTimeSeriesReader timeSeriesReader =  BinaryTimeSeriesReader(fileName,timeSeriesCount,timeSeriesLength);
        timeSeriesReader.open();
        int i = 0;
        while (timeSeriesReader.hasNext()) {
            vector<double> next = timeSeriesReader.next();
            ret[i++] = next;
        }
        timeSeriesReader.close();

    }

    /*NEVER USED
    static vector<vector<double>> readSeriesFromFileAtOnce(string fileName)  {//throws IOException static double[][] readSeriesFromFileAtOnce(string fileName)
        List list = FileUtils.readLines(new File(fileName));
        int importance = list.current_node_size();
        if (StringUtils.isEmpty(list.get(list.current_node_size() - 1).toString()))
            importance = importance - 1;

        vector<double> ts = TimeSeriesReader.readFromString(list.get(0).toString());
        vector<vector<double>> ret = vector<vector<double>>(importance,vector<double>(ts.current_node_size()));

        for (int i = 0; i < ret.current_node_size(); i++) {
            ret[i] = TimeSeriesReader.readFromString(list.get(i).toString());
        }

        return ret;
    }
     */

    static void readSeriesFromBinaryFileAtOnce(string fileName, int tsLength,vector<vector<double>>& ret)  { //throws IOException double[][] readSeriesFromBinaryFileAtOnce(string fileName, int tsLength)
        MY_BASIC_FILE file=MY_BASIC_FILE(fileName);
        long fileSize = file.file_size_in_Byte();
        int count = (int) (fileSize / global_ts_length / sizeof(ts_type));
        file.open_in();
        ret = vector<vector<double>>(count, vector<double>(tsLength)) ; // double[][] ret = new double[importance][tsLength];
        file.read(ret);

        //file.read_dummy(ret);
        file.safe_close();
    }

    /*NEVER USED
    static vector<vector<double>> readSeriesFromFile(string fileName, vector<int>& positions)  {//throws IOException static double[][] readSeriesFromFile(string fileName, vector<int> positions)
        sort(positions.begin(),positions.end());//Arrays.sort(positions);//todo check ,默认 是升序排序
        int tsLength = TimeSeriesFileUtil::getTimeSeriesLength(fileName);
        vector<vector<double>> ret = vector<vector<double>>(positions.current_node_size(),vector<double>(tsLength)); // double[][] ret = new double[positions.length][tsLength];
        BinaryTimeSeriesReader timeSeriesReader =  BinaryTimeSeriesReader(fileName,global_ts_count,global_ts_length);
        timeSeriesReader.open();
        int c = 0;
        int i = 0;
        while (timeSeriesReader.hasNext()) {
            vector<double> next = timeSeriesReader.next();
            if (c == positions[i]) {
                ret[i] = next;
                i++;
                if (i >= positions.current_node_size())
                    break;
            }
            c++;
        }
        timeSeriesReader.close();

        return ret;
    }


    static double minDist(vector<vector<double>> data, vector<double> queryTs) { // static double minDist(double[][] data, vector<double> queryTs)
        double minDist = DOUBLE_MAX_VALUE;
        for (int i = 0; i < data.current_node_size(); i++) {
            double tempDist = F::euclideanDist(data[i], queryTs);
            if (tempDist < minDistBruteDforce) minDist_series = tempDist;
        }
        return minDist2node;
    }
    */

    /*
    static vector<double> readFromFile(string fileName)  {//throws IOException
        string s = FileUtils.readFileToString(new File(fileName));
        return readFromString(s);
    }

    static vector<double> readFromFile(string fileName, int lines)  {//throws IOException
        TimeSeriesReader timeSeriesReader =  TimeSeriesReader(fileName);
        int tsLength = getTimeSeriesLength(fileName);
        vector<double> result = vector<double>(lines * tsLength);
        timeSeriesReader.open();
        for (int i = 0; i < lines; i++) {
            timeSeriesReader.hasNext();
            vector<double> tempTs = timeSeriesReader.next();
            System.arraycopy(tempTs, 0, result, i * tsLength, tsLength);
        }
        timeSeriesReader.close();
        return result;
    }



    static vector<double> readFromString(string str) {
        vector<string> strings = F::splitStr(str,"/n"); //static const string SEPARATOR = " |\t|\n";

        vector<double> ret =  vector<double>(strings.current_node_size());

        for (int i = 0; i < ret.current_node_size(); i++) {
            string s = strings[i];
            if (s.length() > 0)
                ret[i] = atof(s.c_str());
        }
        return ret;
    }

    static void appendToStream(OutputStream os, vector<double> timeSeries) {//throws IOException
        os.write(timeSeries2Line(timeSeries).getBytes());
    }

    static int getTimeSeriesLength(string fileName) {
        int ret = 0;
        //read first line
        TimeSeriesReader tsr =  TimeSeriesReader(fileName);
        try {
            tsr.open();
            if (tsr.hasNext()) {
                ret = tsr.next().current_node_size();
            }
            tsr.close();
        } catch (IOException e) {
            e.printStackTrace();  //To change body of catch statement use File | Settings | File Templates.
        }
        return ret;
    }

    /* NEVER USED
    static void txtFile2BinFile(string txtFileName, string binFileName)  {//throws IOException
        FileOutputStream fos = new FileOutputStream(new File(binFileName));
        DataOutputStream dos = new DataOutputStream(new BufferedOutputStream(fos));
        TimeSeriesReader tsr =  TimeSeriesReader(txtFileName);

        tsr.open();
        while (tsr.hasNext()) {
            vector<double> ts = tsr.next();
            for (int i = 0; i < ts.current_node_size(); i++) {
                dos.writeDouble(ts[i]);
            }
        }
        tsr.close();
        dos.close();
    }

    static string timeSeries2Line(vector<double>& timeSeries) {
        StringBuffer sb = new StringBuffer();
        for (int i = 0; i < timeSeries.current_node_size(); i++) {
            double v = timeSeries[i];
            sb.append(formatter.format(v)).append(" ");
        }
        sb.append_to_buffer("\n");
        return sb.toString();
    }
    */


    /*
    static long getTimeSeriesCount(File fileOrPath)  {//throws IOException
        long ret = 0;
        if (fileOrPath.exists()) {
            if (fileOrPath.isDirectory()) {
                Collection files = FileUtils.listFiles(fileOrPath, null, false);
                for (Object file : files) {
                    File next = (File) file;
                    ret = ret + getTimeSeriesCount(next);
                }
            } else {
                BufferedReader bfr = new BufferedReader(new FileReader(fileOrPath));
                try {
                    string line = bfr.readLine();
                    while (line != null && line.trim().length() > 0) {
                        ret++;
                        line = bfr.readLine();
                    }
                } finally {
                        bfr.close();
                }
            }
        }
        return ret;
    }
     */

};



class DistUtil {
public:
    static double euclideanDist(vector<double>& ts_1, vector<double>& ts_2) {
            double sum = 0;
            int size=ts_1.size();
            for (int i = 0; i < size; i++) {
                double dp = ts_1[i] - ts_2[i];
                sum += dp * dp;
            }
            return sqrt(sum);
        }

    static double minDist(string fileName, vector<double>& queryTs){ //throws IOException
                //open index file;
                BinaryTimeSeriesReader timeSeriesReader = BinaryTimeSeriesReader(fileName, global_ts_count, global_ts_length);
                timeSeriesReader.open();
                double ShortestDist = DOUBLE_MAX_VALUE;
                double tempDist;
                int lineNo = 0;
                int resultLineNo = -1;
                while (timeSeriesReader.hasNext()) {
                    vector<double> tempTimeseries = timeSeriesReader.next();
                    tempDist = DistUtil::euclideanDist(queryTs, tempTimeseries);
                    if (tempDist < ShortestDist) {
                        ShortestDist = tempDist;
                        resultLineNo = lineNo;
                    }
                    lineNo++;
                }
                timeSeriesReader.close();
                cout<<"resultLineNo = " << resultLineNo<<endl;
                return ShortestDist;
        }

        //需要对节点存储数据进行读取与查询
    static double minDistBinarySweries(string fileName, vector<double>& queryTs)  {
                vector<vector<double>> tss;  TimeSeriesFileUtil::readSeriesFromBinaryFileAtOnce(fileName, queryTs.size(),tss); // double[][] tss = TimeSeriesFileUtil.readSeriesFromBinaryFileAtOnce(fileName, queryTs.current_node_size());
                return minDist_series(tss, queryTs);
        }

    static vector<double> minDistBruteDforce(string fileName, vector<vector<double>>& multiTs)  {//todo improve
                //open index file;
                BinaryTimeSeriesReader timeSeriesReader =  BinaryTimeSeriesReader(fileName, global_ts_count, global_ts_length);
                timeSeriesReader.open();
                vector<double> shortestDists =vector<double>(multiTs.size(),DOUBLE_MAX_VALUE);//Arrays.fill(shortestDists, DOUBLE_MAX_VALUE);
                double tempDist;
                int lineNo = 0;
                while (timeSeriesReader.hasNext()) {
                    vector<double> tempTimeseries = timeSeriesReader.next();
                    for (int i = 0; i < shortestDists.size(); i++) {
                        tempDist = DistUtil::euclideanDist(multiTs[i], tempTimeseries);
                        if (tempDist < shortestDists[i]) {
                            shortestDists[i] = tempDist;
                            true_min_pos.at(i)=timeSeriesReader.ts_read;
                        }
                    }

                }
                timeSeriesReader.close();
                return shortestDists;
        }

    static double minDist_series(vector<vector<double>>& tss, vector<double>& queryTs) {// throws IOException  minDist2node(double[][] tss, vector<double> queryTs)
                double ShortestDist = DOUBLE_MAX_VALUE;
                double tempDist;
           //int resultLineNo = -1;
                int size=  tss.size();
                for (int i = 0; i < size; i++) {
                    tempDist = DistUtil::euclideanDist(queryTs, tss[i]);
                    if (tempDist < ShortestDist) {
                        ShortestDist = tempDist;
              //  resultLineNo = i;
                    }
                }
              // cout<<resultLineNo<<endl;
    //        System.out.println("resultLineNo = " + resultLineNo);
                return ShortestDist;
        }

//从第i个位置开始计算
    static double minDist_series(vector<vector<double>>& tss, vector<double>& queryTs,int pos_to_go) {// throws IOException  minDist2node(double[][] tss, vector<double> queryTs)
        double ShortestDist = DOUBLE_MAX_VALUE;
        double tempDist;
        int resultLineNo = -1;
        int size=  tss.size();
        for (int i = pos_to_go; i < size; i++) {
            tempDist = DistUtil::euclideanDist(queryTs, tss[i]);
            if (tempDist < ShortestDist) {
                ShortestDist = tempDist;
                  resultLineNo = i;
            }
        }
        // cout<<"ID of the nearest neighbor is:"<<resultLineNo<<endl;
        //        System.out.println("resultLineNo = " + resultLineNo);
        return ShortestDist;
    }


    static int minDistIndex(vector<vector<double>> tsArray, vector<double> queryTs) {// inDistIndex(double[][] tsArray, vector<double> queryTs)
            int ret = -1;
            double ShortestDist = DOUBLE_MAX_VALUE;
            double tempDist;
            for (int i = 0; i < tsArray.size(); i++) {
                tempDist = DistUtil::euclideanDist(queryTs, tsArray[i]);
                if (tempDist < ShortestDist) {
                    ShortestDist = tempDist;
                    ret = i;
                }
            }
            return ret;
        }
};



#endif //MAIN_CPP_DISTUTIL_H
