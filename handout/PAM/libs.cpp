//
// Created by tonychao on 2021/5/1.
//
#include "globals.h"

typedef   boost::multiprecision::cpp_dec_float_100 H_float;



using namespace::std;

void calculate_mu_std_2_HP(H_float * S, unsigned long long start_pos, unsigned long long end_pos,H_float * mu, H_float* sigma){ //包括前面但是不包括后面
    H_float ex = 0;
    H_float ex2 = 0;
    int w=end_pos-start_pos;
    for (size_t i = start_pos  ; i <end_pos; i++) {
        ex += S[i];
        ex2 += S[i] * S[i];
    }

    //如果方差算出来小于0，只可能是因为数据误差所致
    *mu= ex / w;
    *sigma = ex2 / w;
    auto tmp=*sigma - *mu * *mu;
    if (tmp>0){
        *sigma = tmp;
    } else{
        *sigma=0;
    }
    return ;
}

//为了保证计算精度，返回的方差是平方形式
void calculate_mu_std_2(long double * S, unsigned long long start_pos, unsigned long long end_pos,long double * mu, long double * sigma){ //包括前面但是不包括后面
    long double ex = 0;
    long double ex2 = 0;
    int w=end_pos-start_pos;
    for (size_t i = start_pos  ; i <end_pos; i++) {
        ex += S[i];
        ex2 += S[i] * S[i];
    }

    //如果方差算出来小于0，只可能是因为数据误差所致
    *mu= ex / w;
    *sigma = ex2 / w;
    auto tmp=*sigma - *mu * *mu;
    if (tmp>0){
        *sigma = tmp;
    } else{
        *sigma=0;
    }
    return ;
}

//加权欧式距离
long double weighted_ED_2(vector<long double>&A, vector<long double>&B, vector<long double>& w){
    long double sum=0;
    for (int i=0;i<A.size();i++){
        sum+=(A.at(i)-B.at(i))*(A.at(i)-B.at(i))*w.at(i);
    }
    return sum;
}









//产生随机序列，长度为length，最大值为max的小数，带有两位小数点后数字
vector<long double> random_vector_normal(double max, int length){
    unsigned seed = std::chrono::system_clock::now().time_since_epoch().count();
    std::default_random_engine generator(seed+rand());
    vector<long double > ret=vector<long double>();
    for (int i=0;i<length;i++){
        std::normal_distribution<double> distribution(0.0, 1.0);
        ret.emplace_back(distribution(generator));
    }
    return ret;
}





//放缩形式，将原来最大值限定为max的数组的最大值限定为U
void scale_to_U(vector<long double >&a, long double U, long double max){
    if(U<=0L) {
        cout<<"false U"<<endl;
        exit(4);
    }
    for (int i=0;i<a.size();i++){
        a.at(i)=a.at(i)/max*U;
    }
}




vector<H_float>X_HP(vector<long double> S){
    auto S_HP=vector<H_float>();
    for (int i=0;i<S.size();i++){
        S_HP.emplace_back(S.at(i));
    }
    auto ret=vector<H_float >();//[COS(X),SIN(x)]
    for (int i=0;i<S_HP.size();i++){
        ret.emplace_back(cos(S_HP.at(i)));
    }
    for (int i=0;i<S_HP.size();i++){
        ret.emplace_back(sin(S_HP.at(i)));
    }
    return ret;
}



vector<long double>X(vector<long double> S){
    auto ret=vector<long double >();//[COS(X),SIN(x)]
    for (int i=0;i<S.size();i++){
        ret.emplace_back(cos(S.at(i)));
    }
    for (int i=0;i<S.size();i++){
        ret.emplace_back(sin(S.at(i)));
    }
    return ret;
}

vector<H_float>Q_HP(vector<long double> S,vector<H_float> W){
    auto S_HP=vector<H_float>();
    for (int i=0;i<S.size();i++){
        S_HP.emplace_back(S.at(i));
    }



    auto ret=vector<H_float >();//[wCOS(X),wSIN(x)]
    for (int i=0;i<S.size();i++){
        ret.emplace_back(W.at(i)*cos(S_HP.at(i)));
    }
    for (int i=0;i<S.size();i++){
        ret.emplace_back(W.at(i)*sin(S_HP.at(i)));
    }

    return ret;
}



vector<long double>Q(vector<long double> S,vector<long double> w){
    auto ret=vector<long double >();//[wCOS(X),wSIN(x)]
    for (int i=0;i<S.size();i++){
        ret.emplace_back(w.at(i)*cos(S.at(i)));
    }
    for (int i=0;i<S.size();i++){
        ret.emplace_back(w.at(i)*sin(S.at(i)));
    }

    return ret;
}

int NNNN(int n){
    int ret =1;
    if (n==1){
        return 1;
    } else{
        return n*NNNN(n-1);
    }
}

//正弦函数通项
H_float sin_n_(H_float x,int n){
    int end =2*n-1;
    return pow(-1,n+1) * pow(x,end)/NNNN(end);
}

H_float mySIN(H_float x){
    H_float watch=x; //余项
    H_float ret=0;
    int count=1;
    while (watch>1E-100L){
        ret+=sin_n_(x,count);
        count++;
        watch*=x;watch*=x;
    }
    return ret;

}

H_float myCOS(H_float x){
    return 0;
}


//通过系数调整w的值
void scale_W(vector<long double>& W, double fax){
    long double sum_2=0;
    for (int i=0;i<W.size();i++){ sum_2+=W.at(i)*W.at(i); }

    long double sum=0;
    for (int i=0;i<W.size();i++){sum+=W.at(i);}

    long double scale_factor= sum / sum_2; //使目前的（1-w)^2 最小

    for (int i=0;i<W.size();i++){
        W.at(i)= W.at(i) * scale_factor*fax;
    }
    //double mean=sum/W.size();
    //scale_factor=sqrt(W.size())/sqrt(sum_2);
    //scale_factor/=(sum/W.size());
    //scale_factor/=(mean*W.size());
    //scale_factor*=(fax/10);
}

//输出的vector 是一个长度为segment_number * series length 的向量，分别代表这个元素是否在第一，第二，第三。。个集合中出现
vector<bool> order_to_binary(int segment_number, vector<int>& order){
    int series_length=order.size();
    int seg_length= series_length / segment_number;
    int last_seg_length= seg_length + series_length - segment_number * seg_length;
    vector<bool>ret =vector<bool>(segment_number * series_length, false);

    for(int i=0; i < segment_number - 1; i++){
        int start_pos=seg_length*i;
        int end_pos=seg_length*(i+1);//不含
        for (int j=start_pos;j<end_pos;j++){
            int pos=i*series_length+order.at(j);
            ret.at(pos)=true;
        }
    }

    //最后一节
    int start_pos=series_length-last_seg_length;
    int end_pos=series_length;//不含
    for (int j=start_pos;j<end_pos;j++){
        int pos= (segment_number - 1) * series_length + order.at(j);
        ret.at(pos)=true;
    }
    return  ret;
}



