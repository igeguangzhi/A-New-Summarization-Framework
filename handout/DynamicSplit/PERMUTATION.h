//
// Created by admin on 2022/9/24. 
//

#include "../globals.h"

#ifndef MAIN_CPP_PERMUTATION_H
#define MAIN_CPP_PERMUTATION_H


class PERMU{
public:


//返回一个有序的元素,约束是动态数组的空间大小必须事先准备好
    template <class T>
    static void set_by_order_T_F(vector<T> &A ,vector<T> &A_ordered,vector<int>& order){
        int_fast32_t size=A_ordered.size();
        for(int_fast32_t i=0;i<size;i++){
            A_ordered[i]=A[order[i]];
        }
        return;
    }



    //增加划分点,edv_point 作为前一个序列的 end ， dev_point+1 是下一个序列的 start，所以dev_point+1 \leq n-2
    static ARRANGEMENT add_dev_point(int dev_point,ARRANGEMENT& A){
        //cout<<dev_point<<endl;
        if (dev_point>=A.end.at(A.end.size()-1)){
            cout<<"false dev pint"<<endl;
        }
        auto B=A;

        // 定位 //start(i)~end(i);
        int i;
        if (dev_point<=A.end.at(0)){
            i=0;
        }
            //else if (dev_point>A.start.at(A.start.size()-1)){
            //    i=A.start.size()-1;
            //}
        else{
            for (i=0;i<A.end.size();i++){
                if (A.end[i]>=dev_point){
                    break;
                }
            }
        }

        //拆分并插入新的分段
        int start=A.start.at(i);
        int end =A.end.at(i);
        if (dev_point==end) {
            return  B;
        }else{
            B.start.at(i)=start;
            B.start.insert(B.start.begin()+i+1, dev_point+1);
            B.end.at(i)=dev_point;
            B.end.insert(B.end.begin()+i+1, end);
            B.length.at(i)=B.end.at(i)-B.start.at(i)+1;
            B.length.insert(B.length.begin()+i+1,B.end.at(i+1)-B.start.at(i+1)+1);

        }
        return B;
    }




//返回一个有序的元素

    static void set_by_order_T(vector<double> &A ,vector<double> &A_ordered,vector<int>& order){
        for(int i=0;i<A.size();i++){
            A_ordered.emplace_back(A.at(order.at(i)));
        }
        return;
    }






    template <class T>
    static vector<T> minus__( vector<T>& A,vector<T>& B){
        auto ret=vector<T>(A.size(),0);
        for (int i=0;i<A.size();i++){
            ret.at(i)=A.at(i)-B.at(i);
        }
        return ret;
    }



    //
    template <class T>
    static vector<T> base_data( vector<vector<T>>& data_set){
        if (data_set.size()==0){
            auto sum=vector<T>(1,-1);
            return sum;
            cout<<"an empty group!"<<endl;
        }
        auto sum=vector<T>(data_set.at(0).size(),0);
        for (int i=0;i<data_set.size();i++){
            for (int j=0;j<data_set.at(0).size();j++){
                sum.at(j)+=data_set.at(i).at(j);
            }
        }

        for (int j=0;j<data_set.at(0).size();j++){
            sum.at(j)/=data_set.size();
        }

        return sum;
    }



    //输出的vector 是一个长度为segment_number * series length 的向量，分别代表这个元素是否在第一，第二，第三。。个集合中出现
    static void order_to_binary(ARRANGEMENT& ARR){
        int series_length=ARR.order.size();
        int segment_number=ARR.end.size();
        vector<bool>ret =vector<bool>(segment_number * series_length, false);

        for(int i=0; i < segment_number - 1; i++){
            int start_pos=ARR.start.at(i);
            int end_pos=ARR.end.at(i)+1;//不含
            for (int j=start_pos;j<end_pos;j++){
                int pos=i*series_length+ARR.order.at(j);
                ret.at(pos)=true;
            }
        }

        ARR.order_binary=ret;
        return;
    }






};



//一个递归调用函数
static void split(vector<vector<double>>& TSS, int start,int end, vector<short> & rets){ //todo 可以优化

    if (end-start<10){
        return;
    }
    vector<double> sum_left=vector<double>(TSS.size(),0); //每条序列左侧和
    vector<double> sum_right=vector<double>(TSS.size(),0);
    vector<double> sum_square_left=vector<double>(TSS.size(),0); //每条序列左侧和
    vector<double> sum_square_right=vector<double>(TSS.size(),0);

    //初始化
    for (int id=0;id<TSS.size();id++){
        for (int i=start;i<end;i++){ //每条数据序列 从 start 到 end 的和
            sum_right.at(id)+=TSS.at(id).at(i);
            sum_square_right.at(id)+=TSS.at(id).at(i)*TSS.at(id).at(i);
        }
    }

    vector<double> original_sum=sum_right;
    vector<double> original_square_sum=sum_square_right;

    //一格一格寻找


    int l_left=0,l_right=end- start;

    double origin_min_sum= *min_element(original_sum.begin(),original_sum.end());
    double origin_max_sum=*max_element(original_sum.begin(),original_sum.end());
    double origin_score=pow((origin_max_sum-origin_min_sum),2)/(end-start);


    vector<double> original_std=vector<double>(TSS.size());
    for (int id=0;id<TSS.size();id++){
        original_std.at(id)=(original_square_sum.at(id)/(end-start))-pow(original_sum.at(id)/(end-start),2);
    }

    double origin_max_std=*max_element(original_std.begin(),original_std.end());
    double origin_min_std=*min_element(original_std.begin(),original_std.end());
    //origin_score+=pow(origin_max_std-origin_min_std,2)*(end-start);




    double  sum_score=DOUBLE_MAX_VALUE;
    int id_____=-1;

    for (int i=start;i<end-1;i++){ //最后一步，如果不是end-1的话，l_right=0了就
        l_left++;
        l_right--;
        vector<double> std_left=vector<double>(TSS.size());
        vector<double> std_right=vector<double>(TSS.size());

        for (int id=0;id<TSS.size();id++){

            sum_left.at(id)+=TSS.at(id).at(i);
            sum_right.at(id)-=TSS.at(id).at(i);
            sum_square_left.at(id)+=TSS.at(id).at(i)*TSS.at(id).at(i);
            sum_square_right.at(id)-=TSS.at(id).at(i)*TSS.at(id).at(i);
            double average_=original_sum.at(id)/(end-start);
            double l_average= sum_left.at(id)/l_left;
            double r_average=sum_right.at(id)/l_right;
            std_left.at(id)=sum_square_left.at(id)/ l_left-l_average*l_average;
            std_right.at(id)=sum_square_right.at(id)/l_right-r_average*r_average;
        }





        double min_sum_left=* min_element(sum_left.begin(),sum_left.end());
        double max_sum_left=* max_element(sum_left.begin(),sum_left.end());
        double min_sum_right=*min_element(sum_right.begin(),sum_right.end());
        double max_sum_right=*max_element(sum_right.begin(),sum_right.end());
        double  score1=pow((max_sum_left-min_sum_left),2)/l_left;
        double  score2=pow((max_sum_right-min_sum_right),2)/l_right;


        double min_std_left=*min_element(std_left.begin(),std_left.end());
        double max_std_left=*max_element(std_left.begin(),std_left.end());
        double min_std_right=*min_element(std_right.begin(),std_right.end());
        double max_std_right=*max_element(std_right.begin(),std_right.end());

        double  score3=pow((min_std_left-max_std_left),2)*l_left;
        double  score4=pow((min_std_right-max_std_right),2)*l_right;

        double dist_improve=0;




        if (sum_score>score1+score2){
            sum_score=score1+score2;
            id_____=i;
        }

    }
    if(origin_score*0.5>sum_score){ //说明效果更好了

        rets.emplace_back(id_____+1);
        cout<<id_____+1<<endl;
        split(TSS,start,id_____+1,rets);
        split(TSS,id_____+1,end,rets);
    }
}



#endif //MAIN_CPP_PERMUTATION_H
