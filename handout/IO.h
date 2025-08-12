//
// Created by DELL on 2024/9/15.
//


#include "./globals.h"
#ifndef TIME_SERIES_IO_H
#define TIME_SERIES_IO_H

class MY_BASIC_FILE{
public:
    string path;
    ifstream dataFileIn;
    ofstream dataFileOut;
    bool inmode= false;
    bool outmode= false;
    bool asciiMode= false;

    //a really bad way, but works on multi plantforms and does not involoves C++ 17
   bool exists(){
       ifstream df ;
       df.open(this->path, ios::in | ios::binary);
       if(!df.is_open()){
           df.close();
         return false;
       } else{
           df.close();
           return  true;
       }
   }

   //这个是一个危险的操作
   void safe_delete(){
       this->safe_close();
       if( remove( this->path.c_str() ) != 0 )
           perror( "Error deleting file" );
       else
           puts( "File successfully deleted" );

       cout<<"this is a fool operation"<<endl;
   }

    explicit MY_BASIC_FILE(){

    }

    explicit MY_BASIC_FILE(string path){
        this->path=path;
    }


    long long file_size_in_Byte(){
        D(cout<<"Warnning, this method should not be used on learge files on Windows, since gcc 64 only have 32 bit int current_node_size"<<endl);
        this->open_in();
        this->dataFileIn.seekg(0, ios::end);
        long long  file_size = this->dataFileIn.tellg();
        this->safe_close();
        return file_size;
    }

    //输出形式
    void open_out(){
        this->inmode= false; this->outmode=true; this->asciiMode= false;
        dataFileOut.open(this->path, ios::out | ios::binary);
        if(!dataFileOut.is_open()){
            cerr<<this->path <<" is closed !!";
            exit(4);
        }
    }

    //追加形式
    void open_bin_append(){
        this->inmode=false; this->outmode=true; this->asciiMode= false;
        dataFileOut.open(this->path, ios::app | ios::binary);
        if(!dataFileOut.is_open()){
            cerr<<this->path <<" is closed !!";
            exit(4);
        }
    }


    //字符形式
    void open_ascii_out(){
        this->inmode=false; this->outmode=true; this->asciiMode=true;
        dataFileOut.open(this->path, ios::out);
        if(!dataFileOut.is_open()){
            cerr<<this->path <<" is closed !!";
            exit(4);
        }
    }

    //字符形式 追加
    void open_ascii_append(){
        this->inmode=false; this->outmode=true; this->asciiMode=true;
        dataFileOut.open(this->path, ios::app);
        if(!dataFileOut.is_open()){
            cerr<<this->path <<" is closed !!";
            exit(4);
        }
    }

    //默认形式
    void open_object_out(){
        this->inmode=false; this->outmode=true; this->asciiMode=true;
        dataFileOut.open(this->path,ios::out);
        if(!dataFileOut.is_open()){
            cerr<<this->path <<" is closed !!";
            exit(4);
        }
    }


    //默认形式
    void open_object_in(){
        this->inmode=true; this->outmode= false; this->asciiMode=true;
        dataFileIn.open(this->path,ios::in);
        if(!dataFileIn.is_open()){
            check_flags_in();
            cerr<<this->path <<" is closed !!";
            exit(4);
        }
    }

    //默认形式
    void open_object_out_binary(){
        this->inmode=false; this->outmode=true; this->asciiMode= false;
        dataFileOut.open(this->path,ios::out| ios::binary);
        if(!dataFileOut.is_open()){
            cerr<<this->path <<" is closed !!";
            exit(4);
        }
    }

    //默认形式
    void open_object_in_binary(){
        this->inmode=true; this->outmode= false; this->asciiMode= false;
        dataFileIn.open(this->path,ios::in| ios::binary);
        if(!dataFileIn.is_open()){
            check_flags_in();
            cerr<<this->path <<" is closed !!";
            exit(4);
        }
    }


    void open_in(){
        this->inmode=true; this->outmode= false; this->asciiMode= false;
        dataFileIn.open(this->path, ios::in | ios::binary);
        D(cout<<"DEBUG: open file at :"<<this->path<<endl);
        if(!dataFileIn.is_open()){
            cerr<<this->path <<" is closed !!";
            exit(4);
        }
    }

    void open_ASCII_in(){
        this->inmode=true; this->outmode= false; this->asciiMode= true;
        dataFileIn.open(this->path, ios::in);
        D(cout<<"DEBUG: open file at :"<<this->path<<endl);
        if(!dataFileIn.is_open()){
            cerr<<this->path <<" is closed !!";
            exit(4);
        }
   }

    vector<double> read_by_count(int ts_length){
        auto ret=vector<double>(ts_length);
        if (this->inmode&&!(this->outmode)){ //两个flag 保证文件本身没有问题



            for (int i=0;i<ts_length;i++){
               dataFileIn>> ret.at(i);
            }


        }
        else{
            cerr<<" "<<this->path<<": the file does not openned in any output mode!"<<endl;
            exit(4);
        }
        return ret;
    }



    //因为常量 string的问题，不能直接引用构造的字符串对象
    void println(string str){
        str=str+"\n";
        this->write(str);
        return;
    }


    // write 2D-double vector
    void write(vector<vector<double>>& data2D){
        if (!(this->inmode)&&this->outmode){
            auto size=data2D.size();
            for (int i=0;i<size;i++){
                dataFileOut.write((char*) &(data2D[i][0]), data2D.at(i).size()* sizeof(double));
            }
        }
        else{
            cerr<<" "<<this->path<<": the file does not openned in any output mode!"<<endl;
            exit(4);
        }
    }

    void write2DSAX(vector<vector<sax_type>>& data2d){
       for (int i=0; i < data2d.size(); i++){
               dataFileOut.write((char*) &(data2d[i][0]), data2d.at(i).size() * sizeof(sax_type));
       }
   }




    // write double vector
    void write(vector<double>& data){
        if (!(this->inmode)&&this->outmode){
            dataFileOut.write((char*) &data[0], data.size()* sizeof(double));
        }
        else{
            cerr<<" "<<this->path<<": the file does not openned in any output mode!"<<endl;
            exit(4);
        }
    }


    void write(double data){
        if (!(this->inmode)&&this->outmode){
            dataFileOut.write((char*) &data, sizeof(double));
        }
        else{
            cerr<<" "<<this->path<<": the file does not openned in any output mode!"<<endl;
            exit(4);
        }
    }

    //write string但是并不自带换行和分隔符
    void write(string str){
        if (!(this->inmode)&&this->outmode){ //两个flag 保证文件本身没有问题
            dataFileOut<<str;
        }
        else{
            cerr<<" "<<this->path<<": the file does not openned in any output mode!"<<endl;
            exit(4);
        }
        return;
    }

    //read double vector
    void read(vector<double>& data){
        if (this->inmode&&!(this->outmode)){ //两个flag 保证文件本身没有问题
            dataFileIn.read((char*)(&data[0]),data.size()* sizeof(double));
        }
        else{
            cerr<<" "<<this->path<<": the file does not openned in any output mode!"<<endl;
            exit(4);
        }
    }

    //read double vector
    void read(vector<vector<sax_type>>& data){
        if (this->inmode&&!(this->outmode)){ //两个flag 保证文件本身没有问题

            for(int i=0;i<data.size();i++){
                dataFileIn.read((char*)(&data[i][0]),data.at(i).size()* sizeof(sax_type));
            }

        }
        else{
            cerr<<" "<<this->path<<": the file does not openned in any output mode!"<<endl;
            exit(4);
        }
    }


    void read2(vector<vector<double>>& data2d){
        if (this->inmode&&!(this->outmode)){ //两个flag 保证文件本身没有问题
            int series_length=data2d.at(0).size();


            long long read_size=series_length* sizeof(double);
            try {
                for (int i=0;i<data2d.size();i++){
                    dataFileIn.read((char*)&(data2d[i][0]),read_size);
                }
            }
            catch (std::ios_base::failure& e) {
                cout << e.what() << '\n'<<endl;
            }


        }
        else{
            cerr<<" "<<this->path<<": the file does not openned in any output mode!"<<endl;
            exit(4);
        }
    }




    void read(vector<vector<double>>& data2d){
        if (this->inmode&&!(this->outmode)){ //两个flag 保证文件本身没有问题
            int series_length=data2d.at(0).size();
            vector<double> d1D=vector<double>(data2d.size()*series_length);

            long long read_size=d1D.size()* sizeof(double);
            try {
                dataFileIn.read((char*)(&d1D[0]),read_size);
            }
            catch (std::ios_base::failure& e) {
                cout << e.what() << '\n'<<endl;
            }

            for (int i=0;i<data2d.size();i++){
                std::copy(&d1D[i*series_length], &d1D[i*series_length]+series_length, &(data2d[i][0]));
            }
        }
        else{
            cerr<<" "<<this->path<<": the file does not openned in any output mode!"<<endl;
            exit(4);
        }
    }


    void read_dummy(vector<vector<double>>& data2d){
        if (this->inmode&&!(this->outmode)){ //两个flag 保证文件本身没有问题
            int series_length=data2d.at(0).size();
            vector<double> d1D=vector<double>(data2d.size()*series_length);


            long long read_size=d1D.size()* sizeof(double);
            try {
                dataFileIn.read((char*)(&d1D[0]),read_size);
            }
            catch (std::ios_base::failure& e) {
                cout << e.what() << '\n'<<endl;
            }

            for (int i=0;i<data2d.size();i++){
               // std::copy(&d1D[i*series_length], &d1D[i*series_length]+series_length, &(data2d[i][0]));
            }
        }
        else{
            cerr<<" "<<this->path<<": the file does not openned in any output mode!"<<endl;
            exit(4);
        }
    }




    bool check_flags_in(){
        if (dataFileIn.fail()){
            cout<<"fail_flag"<<endl;
            cerr << "Error: " << strerror(errno)<<endl;
            return  false;
        }
        if(!dataFileIn.is_open()){
            cout<<"not_open_flag"<<endl;
            cerr << "Error: " << strerror(errno)<<endl;
            return false;
        }
        if(dataFileIn.eof()){
            cout<<"eof_flag"<<endl;
            cerr << "Error: " << strerror(errno)<<endl;
            return false;
        }
        if (dataFileIn.bad()){
            cout<<"bad_flag"<<endl;
            cerr << "Error: " << strerror(errno)<<endl;
            return false;
        }
        D(cout<<"file is OKAY"<<endl);
        return true;
    }

    bool check_flags_out(){
        if (dataFileOut.fail()){
            cout<<"fail_flag"<<endl;
            return  false;
        }
        if(!dataFileOut.is_open()){
            cout<<"not_open_flag"<<endl;
            return false;
        }
        if(dataFileOut.eof()){
            cout<<"eof_flag"<<endl;
            return false;
        }
        if (dataFileOut.bad()){
            cout<<"bad_flag"<<endl;
            return false;
        }
        D(cout<<"file is OKAY"<<endl);
        return true;
    }


    void safe_close(){
        if (this->inmode&&!(this->outmode)){
            if (!check_flags_in()){
                cout<<"error in closing files!"<<endl;
                exit(5);
            }
            this->dataFileIn.close();
        }

        else if(!(this->inmode)&&this->outmode){
            if (!check_flags_out()){
                cout<<"error in closing files!"<<endl;
                exit(5);
            }
            this->dataFileOut.close();
        }
        D(cout<<" file closed!!"<<endl);
        this->inmode=false;
        this->outmode= false;
        this->asciiMode= false;
        return;
    }
};


class MY_MXL{
public:
    string str;
    //写到“TREE STRUCTER” 文件中
    void write(string op){
        MY_BASIC_FILE file=MY_BASIC_FILE("./TREE_STRUCTER"+ op+".xml");
        file.open_ascii_out();
        file.write(str);
        cout<<"the xml file has been dumped into file ./TREE_STRUCTER.xml"<<endl;
        file.safe_close();
        return;
    }

    void append_to_buffer(const string& input){
        str=str+input;
        return;
    }



};



#endif //TIME_SERIES_IO_H
