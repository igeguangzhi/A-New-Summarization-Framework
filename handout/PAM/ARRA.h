//
// Created by tonychao on 2022/4/1.
//

#include "../globals.h"
#include "ORDER_FUNCS.h"
#include "libs.h"
#ifndef WEIGHTED_OBJ_H
#define WEIGHTED_OBJ_H


class ARRA{
public:

    static ARRANGEMENT add_dev_point(int dev_point,ARRANGEMENT& A){ //todo improve
        if (dev_point>=A.end.at(A.end.size()-1)){
            cout<<"false dev pint"<<endl;
        }
        auto new_arrangement=A;


        int i;
        if (dev_point<=A.end.at(0)){
            i=0;
        }
        else{
            for (i=0;i<A.end.size();i++){
                if (A.end[i]>=dev_point){
                    break;
                }
            }
        }

        //拆分并插入新的分段
        if (dev_point==A.end.at(i)) {
            return  new_arrangement;
        }else{
            new_arrangement.start.at(i)=A.start.at(i);
            new_arrangement.start.insert(new_arrangement.start.begin() + i + 1, dev_point + 1);
            new_arrangement.end.at(i)=dev_point;
            new_arrangement.end.insert(new_arrangement.end.begin() + i + 1, A.end.at(i));
            new_arrangement.length.at(i)= new_arrangement.end.at(i) - new_arrangement.start.at(i) + 1;
            new_arrangement.length.insert(new_arrangement.length.begin() + i + 1, new_arrangement.end.at(i + 1) - new_arrangement.start.at(i + 1) + 1);

            //
            new_arrangement.devpoints_insequence.emplace_back(dev_point);
        }
        return new_arrangement;
    }

    //利用Arrangemnt里面的信息实现Obj函数的计算
    static double Obj(vector<double>& X_ordered,ARRANGEMENT& A){
        double sum_sig_2=0;
        for (int i=0;i<A.end.size();i++){
            double mu,sigma;
            calculate_mu_std<double>(&X_ordered[0],  A.start.at(i), A.end.at(i)+1, &mu, &sigma); //包括前面但是不包括后面
            sum_sig_2+=A.length.at(i)*sigma*sigma;
        }
        return sum_sig_2;
    }

    //计算未经排序好的序列 的Obj的函数值
    static double Obj_unsorted(vector<double>& X,ARRANGEMENT& A){ //o(d)
        auto X_ordered=vector<double>(X.size(),0);    ORDER_FUNCS::set_by_order_T_F<double>(X,X_ordered,A.order);
        double sum_sig_2=0, mu,sigma_2;
        for (int i=0;i<A.end.size();i++){
            calculate_mu_std_2F<double>(&X_ordered[0], A.start.at(i), A.end.at(i) + 1, &mu, &sigma_2); //包括前面但是不包括后面
            sum_sig_2+=A.length.at(i)*sigma_2;
        }
        return sum_sig_2;
    }

    static vector<vector<bool>> get_base_mask(int ts_length,int max_index_budget){

        int seg_length=ts_length/max_index_budget;
        vector<vector<bool>> mask= vector<vector<bool>>(max_index_budget,vector<bool>(ts_length,false));
        for (int i=0;i<max_index_budget;i++){
            for (int j=seg_length*i;j<seg_length*(i+1);j++){
                mask.at(i).at(j)=true;
            }
        }
        for (int i=seg_length*max_index_budget;i<ts_length;i++){
            mask.at(max_index_budget-1).at(i)=true;
        }
        return  mask;
    }



    static ARRANGEMENT get_arrangement_FIXED_SEGMENTS(vector<double>& data, int max_index_budget){

        auto order= ORDER_FUNCS::get_order_T_F<double>(data);   auto data_ordered=vector<double>(data.size());
        ORDER_FUNCS::set_by_order_T_F<double>(data ,data_ordered, order);//

        int n=data.size();
        ARRANGEMENT current_arrange;
        current_arrange.order=order;
        int seg_length=data.size()/max_index_budget;

        for (int i=0;i<max_index_budget;i++){
            current_arrange.start.emplace_back(i*seg_length);
            current_arrange.end.emplace_back((i+1)*seg_length-1);
            current_arrange.length.emplace_back(seg_length);
        }

        current_arrange.end.at(current_arrange.end.size()-1)=data.size()-1;
        current_arrange.length.at(current_arrange.length.size()-1)=data.size()-(max_index_budget-1)*seg_length;

        /*
        for (int k=0;k<current_arrange.end.size();k++){
            cout<<current_arrange.end.at(k)<<" ";
        }
        cout<<Obj(data_ordered,current_arrange)<<endl;
         */
        return  current_arrange;
    }



    //正确的函数安排，速度经过了深度优化，时间复杂度为O（d*max_index_budget）
    static ARRANGEMENT get_arrangement_GREEDY_EVEN(vector<double>& data, int max_index_budget,int final_seg_count){

        auto order= ORDER_FUNCS::get_order_T_F<double>(data);   auto data_ordered=vector<double>(data.size());
        ORDER_FUNCS::set_by_order_T_F<double>(data ,data_ordered, order);//


        int n=data.size();
        int ave_seg_length=n/final_seg_count;
        vector<double> valid_pos=vector<double>();
        for (int i=1;i<final_seg_count;i++){// only n-1 dev_points
            valid_pos.emplace_back(i*ave_seg_length-1);
        }


        ARRANGEMENT current_arrange;
        current_arrange.order=order;
        current_arrange.start.emplace_back(0);
        current_arrange.end.emplace_back(n-1);
        current_arrange.length.emplace_back(n);


        for (int budget=1;budget<max_index_budget;budget++){
            ARRANGEMENT min_arr=current_arrange;
            double max_local_imp=-1;        double mu,sigma;    int best_dev_point=-1;
            vector<double> mu_list=vector<double>();
            for (int i=0;i<current_arrange.start.size();i++){
                calculate_mu_std<double>(&data_ordered[0],  current_arrange.start.at(i),  current_arrange.end.at(i)+1, &mu, &sigma);
                mu_list.emplace_back(mu);
            }


            double mu_1=0;        double mu_2=0;        int i=0,l1,l2;
            for (int dev_point=0;dev_point<n-1;dev_point++){
                if (dev_point==current_arrange.end.at(i)){ //这是一个重复的划分
                    continue;
                }
                if (dev_point>current_arrange.end.at(i)){
                    i++;
                }
                double mu=mu_list.at(i);
                l1=dev_point-current_arrange.start.at(i)+1;
                l2=current_arrange.end.at(i)-(dev_point+1)+1;
                if (l1==1) {//初始化，第一个单元
                    mu_1=data_ordered.at(current_arrange.start.at(i));
                    calculate_mu_std<double>(&data_ordered[0],  current_arrange.start.at(i)+1,  current_arrange.end.at(i)+1, &mu_2, &sigma);
                }
                else{
                    mu_1=(mu_1*(l1-1) + data_ordered.at(dev_point) ) /(l1);
                    mu_2=(mu_2*(l2+1)- data_ordered.at(dev_point))/(l2);
                }


                if ((dev_point+1)%ave_seg_length==0){ //如果不是合法的划分点，就干脆不用更新了计算差值
                    double diff=l1*pow((mu-mu_1),2)+l2*pow((mu-mu_2),2);
                    if (max_local_imp<diff){
                        max_local_imp=diff;
                        best_dev_point=dev_point;

                    }
                }
                else//
                {

                }

            }

            min_arr=add_dev_point(best_dev_point,current_arrange);
            current_arrange=min_arr; //为每个budget 更新
        }


        return  current_arrange;
    }

    //
    static int find_pos_only_sequnce(vector<int>& start_pos, int pos){
        int i=0;
        for ( i=0;i<start_pos.size();i++){
            if (start_pos.at(i)<=pos){
                continue;
            }
            return i-1;
        }
        return i-1;
    }


    //为了防止毫无意义的交换存在，只有当交换对于obj的提升比较大的时候才进行
    static bool over_fit(vector<vector<double>>& tss, vector<vector<double>>& contri, vector<int>& original_pos_list,int i,int min_idx){
        double threashold=tss.size()*1*0.01; //平均每个length 的数据贡献1点 std，然后和整体数量相关
        double diff=contri.at(original_pos_list.at(i)).at(i)-contri.at(min_idx).at(i);
        double percentdiff=(diff)/contri.at(min_idx).at(i);
        if( (contri.at(min_idx).at(i)>0.0001)&&(   ((diff<threashold)&&(percentdiff<0.2))|| (percentdiff<0.01)   )){ //如果置换前后的改变太小就不换了
            return  true;
        }
        if (contri.at(min_idx).at(i)<0.0001){
            return  true;
        }
        return false;
    }

    static vector<vector<bool>>  one_batch_swap_imp(vector<vector<double>> &tss, ARRANGEMENT base_ARR, int max_budget){
        cout<<"using imp strategy"<<endl;
        vector<vector<double>> mu_list=vector<vector<double>>(tss.size(),vector<double>(max_budget,0));
        for (int i=0;i<tss.size();i++){
            for (int k=0;k<max_budget;k++){
                double mu,std;
                calculate_mu_std(&tss.at(i)[0],base_ARR.start.at(k),base_ARR.end.at(k)+1,&mu,&std);
                mu_list.at(i).at(k)=mu;
            }
        }


        vector<vector<double>> COV=vector<vector<double>>(max_budget,vector<double>(tss.at(0).size(),0));
        for (int k=0;k<max_budget;k++){
            for (int i=0;i<tss.at(0).size();i++){
                COV.at(k).at(i)=0;
                for (int cnt=0;cnt<tss.size();cnt++){
                    COV.at(k).at(i)+=mu_list.at(cnt).at(k)*tss.at(cnt).at(i);
                }
            }
        }

        vector<double> sum_mu2=vector<double>(max_budget,0);
        for(int k=0; k<max_budget; k++){
            for (int j=0;j<tss.size();j++){
                sum_mu2.at(k)+=pow(mu_list.at(j).at(k), 2);
            }
        }

        vector<double> sum_xi_2=vector<double>(tss.at(0).size(),0);
        for (int i=0;i<tss.size();i++){
            for (int j=0;j<tss.at(0).size();j++){
                sum_xi_2.at(j)+=pow(tss.at(i).at(j),2);
            }
        }


        //计算交换代价矩阵 O(mk)
        vector<vector<double>> contri=vector<vector<double>>(max_budget,vector<double>(tss.at(0).size(),0));
        for (int k=0;k<max_budget;k++){
            for (int i=0;i<tss.at(0).size();i++){
                contri.at(k).at(i)=sum_xi_2.at(i)+sum_mu2.at(k)-2*COV.at(k).at(i);
            }
        }


        //计算起始位置列表
        vector<int>  original_pos_list=vector<int>(tss.at(0).size());
        for (int i=0;i<tss.at(0).size();i++){
            original_pos_list.at(i)= find_pos_only_sequnce(base_ARR.start, i);
        }

        //调整记录并进行交换
        vector<vector<bool>> mask= vector<vector<bool>>(base_ARR.start.size(),vector<bool>(tss.at(0).size(),false));
        for (int i=0;i<tss.at(0).size();i++){
            double min=DOUBLE_MAX_VALUE;  double min_with_rep=DOUBLE_MAX_VALUE;
            int min_idx=-1; int min_idx_rep=-1;
            for (int k=0;k<max_budget;k++){
                double cost=contri.at(k).at(i);         //未修正的距离
                double cost_rep=-1;
                int seg_k_length=base_ARR.length.at(k);

                if (k==original_pos_list.at(i)){
                    if (seg_k_length>1)     cost_rep=cost*1.0*seg_k_length/(seg_k_length-1);
                }
                else{
                    cost_rep=cost*1.0*seg_k_length/(seg_k_length+1);
                }

                if (cost<min){
                    min=cost;
                    min_idx=k;
                }
                if (cost_rep<min_with_rep){
                    min_with_rep=cost_rep;
                    min_idx_rep=k;
                }
            }


            //防止过拟合并在非修正情况下运行
            if (original_pos_list.at(i)!=min_idx){
                double diff=contri.at(original_pos_list.at(i)).at(i)-contri.at(min_idx).at(i);
                double percentdiff=(diff)/contri.at(min_idx).at(i);

                if( over_fit( tss, contri,  original_pos_list, i, min_idx)){
                    cout<<"do not change"<<i<<": "<<original_pos_list.at(i)<<" -> "<<min_idx << " diff: " <<diff<<"  %diff:"<< percentdiff<<endl;
                    mask.at(original_pos_list.at(i)).at(i)=true;
                }else{
                    cout<<i<<": "<<original_pos_list.at(i)<<" -> "<<min_idx << " diff: " <<diff<<"  %diff:"<< percentdiff<<endl;
                    mask.at(min_idx).at(i)=true;
                }
            }
            else{
                mask.at(original_pos_list.at(i)).at(i)=true;
            }
        }
        return mask;
    }

    //不改变 arrange
    static void get_mu_std_list_according_to_code(vector<vector<bool>>& arrange, vector<double>& ts, vector<double> &avg, vector<double>& std, vector<int>& length ){

        int ts_len=ts.size();
        int K=arrange.size();
        if ((avg.size() != K) || (std.size() != K) || (length.size() != K)){
            cout<<"worng length of vector"<<endl;
            exit(4);
        }

        for (int i=0;i<K;i++){
            double ex=0;  double ex2=0;   int cnt=0;
            for (int j=0; j < ts_len; j++){
                if (arrange[i][j]){
                    ex+=ts[j];
                    ex2+=ts[j]*ts[j];
                    cnt++;
                }
            }

            //一个特殊情况，相当于均值和方差在这个情况下没有位置
            if(cnt==0){
                avg.at(i)=0;
                std.at(i)=-1;
                length.at(i)=0;
                cout<<"AN EMPTY SEG"<<endl;
                exit(4);
            }

            avg[i]=ex/cnt;
            double tmp=ex2/cnt-avg[i]*avg[i];
            if(tmp<0) tmp=0;
            std[i]=sqrt(tmp);
            length[i]=cnt;
        }
    }

// mask转为int
    static vector<unsigned  char > mask_to_list(vector<vector<bool>>& mask){

        F::check(mask);
        int K=mask.size();
        int ts_len=mask.at(0).size();
        vector<unsigned  char> seg=vector<unsigned  char>(ts_len,255);
        for (int i=0;i<K;i++){
            int cnt=0;
            for (int j=0;j<ts_len;j++){
                if ( mask.at(i).at(j)) {
                    seg.at(j)=i;
                }
            }
        }
        return seg;
    }


    static void get_mu_std_list_according_to_code_faster( vector<unsigned  char >&list ,int K , vector<double>& ts, vector<double> &avg, vector<double>& std, vector<int>& length ){


        int ts_len=ts.size();
        if ((avg.size() != K) || (std.size() != K) || (length.size() != K)|| (list.size() != ts_len)){
            cout<<"worng length of vector"<<endl;
            exit(4);
        }


        for (int i=0;i<K;i++){
            avg[i]=0;   std[i]=0;  length[i]=0;
        }


        for (int i=0;i<ts_len;i++){
            int seg=list[i];
            avg[seg]+=ts[i];
            std[seg]+=ts[i]*ts[i];
            length[seg]++;
        }

        for (int i=0;i<K;i++){
           if (length[i]==0) {
               cout<<" empty segment"<<endl;
               exit(4);
           }
           avg[i]/=length[i];
           std[i]/=length[i];
           double tmp=std[i]-avg[i]*avg[i];
           if(tmp<0) tmp=0;
            std[i]=sqrt(tmp);
        }
    }



    static int find_pos_form_code(vector<vector<bool>>& code,int i){
        for (int k=0;k<code.size();k++){
            if (code.at(k).at(i)){
                return k;
            }
        }

        cout<<"cannot find the position of this bit"<<endl;
        exit(4);
        return -1;

    }

    static vector<vector<bool>>  one_batch_swap_imp__(vector<vector<double>> &tss,ARRANGEMENT& base_ARR, int max_budget){
        vector<int> order= base_ARR.order;
        vector<vector<bool>> mask= vector<vector<bool>>(base_ARR.start.size(),vector<bool>(tss.at(0).size(),false));
        for (int i=0;i<base_ARR.start.size();i++){
            for (int j=base_ARR.start.at(i);j<=base_ARR.end.at(i);j++){
                mask.at(i).at(order.at(j))=true;
                //cout<< i <<" "<<order.at(j)<<endl;
            }
        }
        int switched_turns;
        return one_batch_swap_imp__(tss,  mask, max_budget,switched_turns);

    }


    static double OBJ_noramlize(vector<vector<bool>>& mask, vector<double>& ts ){
        vector<double> std=vector<double>(mask.size()); vector<double> avg=vector<double>(mask.size()); vector<int> length=vector<int>(mask.size());
        get_mu_std_list_according_to_code(mask, ts, avg, std, length);


        double OBJ=0;
        for (int i=0;i<std.size();i++){
            OBJ+=length[i]*std[i]*std[i];
        }
        return  OBJ;
    }

    //不改变 mask
    static double OBJ_noramlize_fast(vector<unsigned  char>& list,int K, vector<double>& ts ){
        vector<double> std=vector<double>(K); vector<double> avg=vector<double>(K); vector<int> length=vector<int>(K);
        get_mu_std_list_according_to_code_faster(list,K, ts, avg, std, length);

        double OBJ=0;
        for (int i=0;i<std.size();i++){
            OBJ+=length[i]*std[i]*std[i];
        }
        return  OBJ;
    }

    //
    static vector<ARRANGEMENT> get_several_segment(int tslength, int seg_cont){
        vector<ARRANGEMENT> arrangement_list=vector<ARRANGEMENT>();

        // basic even 全体平移
        vector<double> base_ts=vector<double>();
        for (int i=0;i<tslength;i++){
            base_ts.emplace_back(i);
        }
        auto base_arr =ARRA::get_arrangement_FIXED_SEGMENTS(base_ts,seg_cont);      arrangement_list.emplace_back(base_arr);

        int avg_length=tslength/seg_cont;

        //basic shift : 所有点向右平移
        int max_shfit_size=avg_length/2;
        for (int shift_size=1; shift_size <= max_shfit_size; shift_size++){
            auto new_arr=base_arr;
            for (int j=0;j<new_arr.start.size();j++){
                if (j==0){
                    new_arr.end.at(j)+=shift_size;
                    new_arr.length.at(j)+=shift_size;
                }
                else if (j==new_arr.start.size()-1){
                    new_arr.start.at(j)+=shift_size;
                    new_arr.length.at(j)-=shift_size;
                }
                else{
                    new_arr.start.at(j)+=shift_size;
                    new_arr.end.at(j)+=shift_size;
                }

            }
            arrangement_list.emplace_back(new_arr);
        }


        int max_shrink_size=avg_length/2;
        int max_shrink_step=max_shrink_size/seg_cont;
        for (int factor=1;factor<=max_shrink_step;factor++){
            auto new_arr=base_arr;
            for (int j=0;j<new_arr.start.size();j++){
                if (j==0){
                    new_arr.start.at(j)+=j*factor;
                    new_arr.end.at(j)+=(j+1)*factor;
                    new_arr.length.at(j)+=factor;
                }
                else if (j==new_arr.start.size()-1){
                    new_arr.start.at(j)+=j*factor;
                    new_arr.length.at(j)-=(new_arr.start.size()-1)*factor;
                }
                else{
                    new_arr.start.at(j)+=j*factor;
                    new_arr.end.at(j)+=(j+1)*factor;
                    new_arr.length.at(j)+=factor;
                }
            }

            arrangement_list.emplace_back(new_arr);
        }

        return arrangement_list;
    }

    //执行最多l次 loop，最常用的
    static vector<vector<bool>> l_batch_swap_imp__(vector<vector<double>> &tss,ARRANGEMENT base_ARR, int max_budget,int l,double stop_ratio=1.01){

        bool flag_verbose= false;
        bool flag_print= false;
        if (flag_verbose) cout<<"using imp strategy"<<endl;
        if (flag_verbose) cout<<"round 1: "<<endl;
        vector<double> the_transformed_objs=vector<double>();
        auto init =one_batch_swap_imp__(tss, base_ARR,  max_budget);
        for (int batch=0;batch<l-1;batch++){
            int switched_turns;
            init =one_batch_swap_imp__(tss, init,  max_budget,switched_turns);
            F::check(init);

            double avg_obj=0;
            auto list= mask_to_list(init);
            for (int i=0;i<tss.size();i++){
                //avg_obj+= OBJ_noramlize_fast( list,init.size(), tss.at(i) );
                avg_obj+=OBJ_noramlize_fast( list,init.size(), tss.at(i) );
                //avg_obj+= OBJ_noramlize(init,tss.at(i));
            }
            avg_obj/=tss.size();
            the_transformed_objs.emplace_back(avg_obj);

            if (flag_verbose) cout<< "round: "<<batch+1+1<<" the new avg obj is reduced to: "<< avg_obj<< endl;

            if (switched_turns==0){
              if (flag_print)   cout<<"terminated because there is no available swap at round: "<< batch+2 <<endl;
                break;
            }

            if((the_transformed_objs.size()>=2)){
                double obj_this_time=the_transformed_objs.at(the_transformed_objs.size()-1);
                double obj_last_time=the_transformed_objs.at(the_transformed_objs.size()-2);
                if ( obj_this_time* stop_ratio >= obj_last_time){
                    if (flag_print)   cout<<"obj  "<<obj_last_time<<" -> "<<obj_this_time<< " the improvement is: "<< (obj_last_time-obj_this_time)/obj_this_time*100 <<"%,  too slow and the loop is finished at round: "<< batch+2<<endl;
                    break;
                }
            }


        }
        return init;
    }


    //执行最多l次 loop,效率更高
    //mask 版本 //TODO 把这两个合并
    static vector<vector<bool>> l_batch_swap_imp__(vector<vector<double>> &tss,vector<vector<bool>>& mask, int max_budget,int l,double stop_ratio=1.01){

        bool flag_verbose= false;
        bool flag_print= false;
        if (flag_verbose) cout<<"using imp strategy"<<endl;
        vector<double> the_transformed_objs=vector<double>();

        auto init=mask;
        for (int batch=0;batch<l;batch++){
            int switched_turns;
            init =one_batch_swap_imp__(tss, init,  max_budget,switched_turns);

            double avg_obj=0;
            auto list= mask_to_list(init);
            for (int i=0;i<tss.size();i++){
                avg_obj+= OBJ_noramlize_fast( list,list.size(), tss.at(i) ); //avg_obj+= OBJ_noramlize(init,tss.at(i));
            }
            avg_obj/=tss.size();
            the_transformed_objs.emplace_back(avg_obj);

            if (flag_verbose) cout<< "round: "<<batch+1<<" the new avg obj is reduced to: "<< avg_obj<< endl;


            if (switched_turns==0){
                if (flag_print)   cout<<"terminated because there is no available swap at round: "<< batch+1 <<endl;
                break;
            }

            if((the_transformed_objs.size()>=2)){
                double obj_this_time=the_transformed_objs.at(the_transformed_objs.size()-1);
                double obj_last_time=the_transformed_objs.at(the_transformed_objs.size()-2);
                if ( obj_this_time* stop_ratio >= obj_last_time){
                    if (flag_print)   cout<<"obj  "<<obj_last_time<<" -> "<<obj_this_time<< " the improvement is: "<< (obj_last_time-obj_this_time)/obj_this_time*100 <<"%,  too slow and the loop is finished at round: "<< batch+2<<endl;
                    break;
                }
            }


        }
        F::check(init);
        return init;
    }


    static vector<vector<bool>>  one_batch_swap_imp__(vector<vector<double>> &tss, vector<vector<bool>>& base_code, int max_budget,int& real_switched_turns ){
         real_switched_turns=0;
        double estimated_gain=0;
        bool flag_print_details=false;

        int ts_count=tss.size();
        int ts_len=tss.at(0).size();

        //根据 ARRANGEMENT 计算 现有均值 mui n *K O(mn)
        vector<double> std=vector<double>(base_code.size());
        vector<double> avg=vector<double>(base_code.size());
        vector<int> length=vector<int>(base_code.size());//buffer 而已
        if (base_code.size()!=max_budget){
            cout<<"worng"<<endl;
            exit(4);
        }


        auto test_list= mask_to_list(base_code);
       // auto avg2=avg;
       // auto std2=std;
       // auto length2=length;

        vector<vector<double>> mu_list=vector<vector<double>>(tss.size(),vector<double>(max_budget,0));
        for (int i=0;i<ts_count;i++){
            //get_mu_std_list_according_to_code(base_code, tss.at(i), avg, std, length);
            get_mu_std_list_according_to_code_faster(test_list,base_code.size(),tss.at(i), avg, std, length);
            for (int k=0;k<max_budget;k++){
                mu_list[i][k]=avg[k];
            }
        }


        if (false){


            vector<vector<double>> COV=vector<vector<double>>(max_budget,vector<double>(ts_len,0));
            for (int k=0;k<max_budget;k++){
                for (int i=0;i<ts_len;i++){
                    COV.at(k).at(i)=0;
                    for (int cnt=0;cnt<ts_count;cnt++){
                        COV[k][i]+=mu_list[cnt].at(k)*tss[cnt].at(i);
                    }
                }
            }

            vector<double> sum_mu2=vector<double>(max_budget,0);
            for(int k=0; k<max_budget; k++){
                for (int j=0;j<ts_count;j++){
                    sum_mu2.at(k)+=pow(mu_list.at(j).at(k), 2);
                }
            }

            vector<double> sum_xi_2=vector<double>(ts_len,0);
            for (int i=0;i<ts_count;i++){
                for (int j=0;j<ts_len;j++){
                    sum_xi_2.at(j)+=pow(tss[i][j],2);
                }
            }

            //计算交换代价矩阵 O(mk)
            vector<vector<double>> contri=vector<vector<double>>(max_budget,vector<double>(ts_len,0));
            for (int k=0;k<max_budget;k++){
                for (int i=0;i<ts_len;i++){
                    contri[k][i]=sum_xi_2.at(i)+sum_mu2.at(k)-2*COV[k][i];
                }
            }
        }


        vector<vector<double>> contri=vector<vector<double>>(max_budget,vector<double>(ts_len,0));
        for (int cnt=0;cnt<ts_count;cnt++){
            for (int k=0;k<max_budget;k++){
                for (int i=0;i<ts_len;i++){
                    double  diff=mu_list[cnt][k]-tss[cnt][i];
                    contri[k][i]+=diff*diff;
                }
            }
        }


        vector<int>  original_pos_list=vector<int>(ts_len);
        for (int i=0;i<ts_len;i++){
            original_pos_list.at(i)= find_pos_form_code(base_code, i);
        }

        //计算锚点：防止某个segment 变空
        vector<int> elemsnt_from_seg=vector<int>(ts_len,-1);
        vector<int> element_to_seg =vector<int>(ts_len,-1);
        vector<double> diff_list=vector<double>(ts_len,-1);

        vector<vector<bool>> new_mask= vector<vector<bool>>(max_budget, vector<bool>(ts_len, false));
        for (int i=0;i<ts_len;i++){
            double min=DOUBLE_MAX_VALUE;  double min_with_rep=DOUBLE_MAX_VALUE;
            int min_idx=-1; int min_idx_rep=-1;
            for (int k=0;k<max_budget;k++){
                double cost=contri.at(k).at(i);
                double cost_rep=-1;
                int seg_k_length=length.at(k);

                if (k==original_pos_list.at(i)){
                    if (seg_k_length>1)     cost_rep=cost*1.0*seg_k_length/(seg_k_length-1);
                }
                else{
                    cost_rep=cost*1.0*seg_k_length/(seg_k_length+1);
                }

                if (cost<min){
                    min=cost;
                    min_idx=k;
                }
                if (cost_rep<min_with_rep){
                    min_with_rep=cost_rep;
                    min_idx_rep=k;
                }
            }




            //更改 arrangement：
            if (original_pos_list.at(i)!=min_idx){
                double diff=contri.at(original_pos_list.at(i)).at(i)-contri.at(min_idx).at(i);
                double percentdiff=(diff)/contri.at(min_idx).at(i);

                if( over_fit( tss, contri,  original_pos_list, i, min_idx)){
                    if (flag_print_details) cout<<"do not change"<<i<<": "<<original_pos_list.at(i)<<" -> "<<min_idx << " diff: " <<diff<<"  %diff:"<< percentdiff<<endl;
                    elemsnt_from_seg.at(i)=original_pos_list.at(i);
                    element_to_seg.at(i)=original_pos_list.at(i);
                    diff_list.at(i)=0;
                    new_mask.at(original_pos_list.at(i)).at(i)=true;
                }else{

                    if (flag_print_details) cout<<i<<": "<<original_pos_list.at(i)<<" -> "<<min_idx << " diff: " <<diff<<"  %diff:"<< percentdiff<<endl;
                    elemsnt_from_seg.at(i)=original_pos_list.at(i);
                    element_to_seg.at(i)=min_idx;
                    diff_list.at(i)=diff;
                    new_mask.at(min_idx).at(i)=true;
                    real_switched_turns++;
                    estimated_gain+=diff;
                }
            }
            else{//保持原状
                elemsnt_from_seg.at(i)=original_pos_list.at(i);
                element_to_seg.at(i)=original_pos_list.at(i);
                diff_list.at(i)=0;
                new_mask.at(original_pos_list.at(i)).at(i)=true;
            }
        }


        //检查是否有一个segment size变为0
        vector<int>ancker=vector<int>(max_budget,0);
        for (auto to:element_to_seg){
            ancker.at(to)++;
        }

        for (int i=0;i<max_budget;i++){
            if (ancker.at(i)==0){
                if (flag_print_details)cout<<"bad swap: seg "<<i<<" is empty!" <<endl;

                repair(tss, elemsnt_from_seg, i, diff_list, ancker, element_to_seg, new_mask);


            }
        }


        if (flag_print_details) cout<<"[#####round summarization#####]:: switched counts: "<<real_switched_turns<<" estimated gain: "<<estimated_gain<<"  on average ts: "<<estimated_gain/tss.size()<<endl;
        return new_mask;
    }


    static void repair(vector<vector<double>>& tss,vector<int>& elemsnt_from_seg,int i,vector<double>& diff_list,vector<int>& ancker,vector<int>& element_to_seg,vector<vector<bool>>&mask){
        bool flag_verbose=false;
        double min=DOUBLE_MAX_VALUE;
        int min_idx=-1;
        for (int j=0;j<tss.at(0).size();j++){
            if (elemsnt_from_seg.at(j)==i){
                if (diff_list.at(j)<min){
                    min=diff_list.at(j);
                    min_idx=j;
                }
            }
        }

        if (ancker.at(element_to_seg.at(min_idx))<=1){
            if(flag_verbose) cout<<"the reparie cannot be carried out!"<<endl; //无法用简单的方法修复了！
            repair( tss, elemsnt_from_seg, element_to_seg.at(min_idx), diff_list, ancker,element_to_seg,mask);
        }

        mask.at(i).at(min_idx)=true;
        mask.at(element_to_seg.at(min_idx)).at(min_idx)=false;
        ancker.at(i)++;; ancker.at(element_to_seg.at(min_idx))--;
        if(flag_verbose) cout<<"repari:" << min_idx<<" "<< element_to_seg.at(min_idx) << " -> " <<i<<endl;

    }




    static ARRANGEMENT get_arrangement_GREEDY_DEEP_OPT_FIX(vector<double>& data, int max_index_budget){

        auto order= ORDER_FUNCS::get_order_T_F<double>(data);   auto data_ordered=vector<double>(data.size());
        ORDER_FUNCS::set_by_order_T_F<double>(data ,data_ordered, order);//


        int n=data.size();
        ARRANGEMENT current_arrange;
        current_arrange.order=order;
        current_arrange.start.emplace_back(0);
        current_arrange.end.emplace_back(n-1);
        current_arrange.length.emplace_back(n);


        for (int budget=1;budget<max_index_budget;budget++){
            ARRANGEMENT min_arr=current_arrange;
            double max_local_imp=-1;        double mu,sigma;    int best_dev_point=-1;
            //计算均值
            vector<double> mu_list=vector<double>();
            for (int i=0;i<current_arrange.start.size();i++){
                calculate_mu_std<double>(&data_ordered[0],  current_arrange.start.at(i),  current_arrange.end.at(i)+1, &mu, &sigma);
                mu_list.emplace_back(mu);
            }


            double mu_1=0;        double mu_2=0;        int i=0,l1,l2;
            for (int dev_point=0;dev_point<n-1;dev_point++){
                if (dev_point==current_arrange.end.at(i)){
                    continue;
                }
                if (dev_point>current_arrange.end.at(i)){
                    i++;

                }
                double mu=mu_list.at(i); //[start, dev][dev+1,end]
                l1=dev_point-current_arrange.start.at(i)+1;
                l2=current_arrange.end.at(i)-(dev_point+1)+1;
                if (l1==1) {
                    mu_1=data_ordered.at(current_arrange.start.at(i));
                    calculate_mu_std<double>(&data_ordered[0],  current_arrange.start.at(i)+1,  current_arrange.end.at(i)+1, &mu_2, &sigma);
                }
                else{
                    mu_1=(mu_1*(l1-1) + data_ordered.at(dev_point) ) /(l1);
                    mu_2=(mu_2*(l2+1)- data_ordered.at(dev_point))/(l2);
                }

                //计算差值
                double diff=l1*pow((mu-mu_1),2)+l2*pow((mu-mu_2),2);
                if (max_local_imp<diff){
                    max_local_imp=diff;
                    best_dev_point=dev_point;

                }
            }



            min_arr=add_dev_point(best_dev_point,current_arrange);
            current_arrange=min_arr; //为每个budget 更新
        }


        return  current_arrange;
    }



    static ARRANGEMENT get_arrangement_DP(vector<double> data, int max_index_budget){

        double start_time = clock();
        auto test=vector<double> ();

        auto order= ORDER_FUNCS::get_order_T_F<double>(data);
        auto data_ordered=vector<double>();
        ORDER_FUNCS::set_by_order_T<double>(data ,data_ordered, order);

        int n=data.size();
        vector<vector<vector<double>>> CELL=vector<vector<vector<double>>>(n,vector<vector<double>>(n,vector<double >(max_index_budget+1,-1)));
        vector<vector<vector<int>>> DEV_POINT=vector<vector<vector<int>>>(n,vector<vector<int>>(n,vector<int >(max_index_budget+1,-1)));
        vector<vector<vector<int>>> DEV_BUDGET=vector<vector<vector<int>>>(n,vector<vector<int>>(n,vector<int >(max_index_budget+1,-1)));


        for (int budget=1;budget<=max_index_budget;budget++){
            for (int start=0;start<n;start++){
                CELL.at(start).at(start).at(budget)=0;
            }
        }


        double mu,sigma;
        double value;
        for (int start=0;start<n;start++){
            for (int end=start;end <n;end++){
                if (end==start) {
                    value=0;
                }else{
                    calculate_mu_std<double>(&data_ordered[0],  start,  end+1, &mu, &sigma);
                    value=(end-start+1)*sigma*sigma;
                }
                CELL.at(start).at(end).at(1)=value;
            }
        }


        for (int budget=2;budget<=max_index_budget;budget++){
            for (int start=0;start<n;start++){
                for (int end=start;end <n;end++){

                    int best_dev_point; int best_dev_budget;
                    double min_value=1e10;

                    for (int dev_point=start;dev_point<end;dev_point++){
                        for (int dev_budget=1;dev_budget<budget;dev_budget++){
                            double value1=CELL.at(start).at(dev_point).at(dev_budget);
                            double value2=CELL.at(dev_point+1).at(end).at(budget-dev_budget);
                            if (value1<0) {
                                cout<<"ERROR value1"<<endl;

                                exit(4);
                            }
                            if (value2<0){
                                cout<<"ERROR value2"<<endl;
                                exit(4);
                            }
                            double current_value=value1+value2;
                            if ((budget==2)&&(start==0)&&(end==n-1)){
                                test.emplace_back(current_value);
                            }

                            if (current_value<min_value){
                                best_dev_point=dev_point;
                                best_dev_budget=dev_budget;
                                min_value=current_value;
                            }
                        }
                    }
                    CELL.at(start).at(end).at(budget)=min_value;
                    DEV_POINT.at(start).at(end).at(budget)=best_dev_point;
                    DEV_BUDGET.at(start).at(end).at(budget)=best_dev_budget;
                }
            }
        }


        cout<<"best Obj:"<<CELL.at(0).at(n-1).at(max_index_budget) <<endl;
        double end_time = clock();
        cout<<"DP in "<<(end_time-start_time)/CLOCKS_PER_SEC<<"s"<<endl;



        //求解回溯值：
        ARRANGEMENT A;
        A.order=order;
        auto endList=print_path(CELL,  DEV_POINT, DEV_BUDGET,  0,  n-1, max_index_budget);

        for (int i=0;i<endList.size();i++){
            A.end.emplace_back(endList.at(i));
        }

        A.start.emplace_back(0);
        for (int i=0;i<endList.size()-1;i++){
            A.start.emplace_back(endList.at(i)+1);
        }

        for (int i=0;i<endList.size();i++){
            A.length.emplace_back(endList.at(i)-A.start.at(i)+1);
        }


        for (int i=0;i<endList.size();i++){
            for (int j=A.start.at(i);j<=A.end.at(i);j++){
                //       cout<<data_ordered.at(j)<<" ";
            }
            //    cout<<endl;
        }


        //TODO

        return  A;


    }


    static ARRANGEMENT get_arrangement_DP_no_permautation(vector<vector<double>>& tss, int max_index_budget){
        double start_time = clock();
        auto test=vector<double> ();

        //[start]  [end]   [index_budget]  value
        int n=tss.at(0).size();
        vector<vector<vector<double>>> CELL=vector<vector<vector<double>>>(n,vector<vector<double>>(n,vector<double >(max_index_budget+1,-1)));
        vector<vector<vector<int>>> DEV_POINT=vector<vector<vector<int>>>(n,vector<vector<int>>(n,vector<int >(max_index_budget+1,-1)));
        vector<vector<vector<int>>> DEV_BUDGET=vector<vector<vector<int>>>(n,vector<vector<int>>(n,vector<int >(max_index_budget+1,-1)));


        double mu,sigma;
        double value;
        for (int start=0;start<n;start++){
            for (int end=start;end <n;end++){
                if (end==start) {
                    value=0;
                }else{

                    value=0;
                    for (int k=0;k<tss.size();k++){
                        calculate_mu_std<double>(&tss.at(k)[0],  start,  end+1, &mu, &sigma); //包括前面但是不包括后面
                        value+=(end-start+1)*sigma*sigma;
                    }
                }
                CELL.at(start).at(end).at(1)=value;
            }
        }

        //vector<double> cost_list=vector<double>();
        for (int budget=2;budget<=max_index_budget;budget++){
            //cout<<"budget:"<<budget<<endl;
            for (int start=0;start<n;start++){
                //if (start%(n/10)==0) cout<<"start:"<<start<<endl;
                for (int end=start;end<n;end++){
                    int best_dev_point; int best_dev_budget; double min_value=1e10;
                    for (int dev_point=start;dev_point<end;dev_point++){
                        for (int dev_budget=1;dev_budget<budget;dev_budget++){
                            double value1=CELL.at(start).at(dev_point).at(dev_budget);
                            double value2=CELL.at(dev_point+1).at(end).at(budget-dev_budget);
                            double current_value=value1+value2;
                            if ((value1<0)||(value2<0)) {
                                cout<<"ERROR value1 OR value2"<<endl;
                                exit(4);
                            }
                            if ((budget==2)&&(start==0)&&(end==n-1)){
                                //test.emplace_back(current_value);
                                //cout<<"dev_point:"<<dev_point<<"\tbest value:"<<current_value<<endl;
                            }

                            if (current_value<min_value){
                                best_dev_point=dev_point;
                                best_dev_budget=dev_budget;
                                min_value=current_value;
                            }
                        }
                    }
                    CELL.at(start).at(end).at(budget)=min_value;
                    DEV_POINT.at(start).at(end).at(budget)=best_dev_point;
                    DEV_BUDGET.at(start).at(end).at(budget)=best_dev_budget;
                }
            }
        }


        D(cout<<"best Obj:"<<CELL.at(0).at(n-1).at(max_index_budget) <<endl);
        double end_time = clock();
        D(cout<<"DP in "<<(end_time-start_time)/CLOCKS_PER_SEC<<"s"<<endl);
        //time1+=(end_time-start_time)/CLOCKS_PER_SEC;



        ARRANGEMENT A;
        for (int i=0;i<tss.at(0).size();i++){
            A.order.emplace_back(i);
        }

        auto endList=print_path(CELL,  DEV_POINT, DEV_BUDGET,  0,  n-1, max_index_budget);

        for (int i=0;i<endList.size();i++){
            A.end.emplace_back(endList.at(i));
        }

        A.start.emplace_back(0);
        for (int i=0;i<endList.size()-1;i++){
            A.start.emplace_back(endList.at(i)+1);
        }

        for (int i=0;i<endList.size();i++){
            A.length.emplace_back(endList.at(i)-A.start.at(i)+1);
        }

        cout<<"final average:" <<CELL.at(0).at(n-1).at(max_index_budget)/tss.size()<<endl;
        return  A;

    }



    static ARRANGEMENT get_arrangement_DP_no_permautation(vector<double> data, int max_index_budget){

        double start_time = clock();
        auto test=vector<double> ();

        auto data_ordered=data;


        //[start]  [end]   [index_budget]  value //左包右包
        int n=data.size();

        vector<vector<vector<double>>> CELL=vector<vector<vector<double>>>(n,vector<vector<double>>(n,vector<double >(max_index_budget+1,-1)));
        vector<vector<vector<int>>> DEV_POINT=vector<vector<vector<int>>>(n,vector<vector<int>>(n,vector<int >(max_index_budget+1,-1)));
        vector<vector<vector<int>>> DEV_BUDGET=vector<vector<vector<int>>>(n,vector<vector<int>>(n,vector<int >(max_index_budget+1,-1)));

        for (int budget=1;budget<=max_index_budget;budget++){
            for (int start=0;start<n;start++){
                CELL.at(start).at(start).at(budget)=0;
            }
        }



        double mu,sigma;
        double value;
        for (int start=0;start<n;start++){
            for (int end=start;end <n;end++){
                if (end==start) {
                    value=0;
                }else{
                    calculate_mu_std<double>(&data_ordered[0],  start,  end+1, &mu, &sigma); //包括前面但是不包括后面
                    value=(end-start+1)*sigma*sigma;
                }
                CELL.at(start).at(end).at(1)=value;
            }
        }

        for (int budget=2;budget<=max_index_budget;budget++){
            //cout<<"budget:"<<budget<<endl;
            for (int start=0;start<n;start++){
                //if (start%(n/10)==0) cout<<"start:"<<start<<endl;
                for (int end=start;end <n;end++){

                    int best_dev_point; int best_dev_budget;
                    double min_value=1e10;

                    for (int dev_point=start;dev_point<end;dev_point++){
                        for (int dev_budget=1;dev_budget<budget;dev_budget++){ //第一段至少有1个，第二段至少也要有一个
                            double value1=CELL.at(start).at(dev_point).at(dev_budget);
                            double value2=CELL.at(dev_point+1).at(end).at(budget-dev_budget);
                            if (value1<0) {
                                cout<<"ERROR value1"<<endl;

                                exit(4);
                            }
                            if (value2<0){
                                cout<<"ERROR value2"<<endl;
                                exit(4);
                            }
                            double current_value=value1+value2;
                            if ((budget==2)&&(start==0)&&(end==n-1)){
                                test.emplace_back(current_value);
                                //cout<<"dev_point:"<<dev_point<<"\tbest value:"<<current_value<<endl;
                            }

                            if (current_value<min_value){
                                best_dev_point=dev_point;
                                best_dev_budget=dev_budget;
                                min_value=current_value;
                            }
                        }
                    }
                    CELL.at(start).at(end).at(budget)=min_value;
                    DEV_POINT.at(start).at(end).at(budget)=best_dev_point;
                    DEV_BUDGET.at(start).at(end).at(budget)=best_dev_budget;
                }
            }
        }

        D(cout<<"best Obj:"<<CELL.at(0).at(n-1).at(max_index_budget) <<endl);
        double end_time = clock();
        D(cout<<"DP in "<<(end_time-start_time)/CLOCKS_PER_SEC<<"s"<<endl);




        ARRANGEMENT A;
        for (int i=0;i<data.size();i++){
            A.order.emplace_back(i);
        }

        auto endList=print_path(CELL,  DEV_POINT, DEV_BUDGET,  0,  n-1, max_index_budget);

        for (int i=0;i<endList.size();i++){
            A.end.emplace_back(endList.at(i));
        }

        A.start.emplace_back(0);
        for (int i=0;i<endList.size()-1;i++){
            A.start.emplace_back(endList.at(i)+1);
        }

        for (int i=0;i<endList.size();i++){
            A.length.emplace_back(endList.at(i)-A.start.at(i)+1);
        }


        for (int i=0;i<endList.size();i++){
            for (int j=A.start.at(i);j<=A.end.at(i);j++){
                //       cout<<data_ordered.at(j)<<" ";
            }
            //    cout<<endl;
        }


        //TODO

        return  A;


    }



    static ARRANGEMENT get_arrangement_GREEDY(vector<double> data, int max_index_budget){


        auto order= ORDER_FUNCS::get_order_T_F<double>(data);
        auto data_ordered=vector<double>();
        ORDER_FUNCS::set_by_order_T<double>(data ,data_ordered, order);//

        int n=data.size();


        ARRANGEMENT current_arrange;
        current_arrange.order=order;
        current_arrange.start.emplace_back(0);
        current_arrange.end.emplace_back(n-1);
        current_arrange.length.emplace_back(n);

        for (int budget=1;budget<max_index_budget;budget++){
            ARRANGEMENT min_arr=current_arrange;
            double min=Obj(data_ordered,current_arrange);
            for (int dev_point=0;dev_point<n-1;dev_point++){
                ARRANGEMENT tmp_arr=add_dev_point(dev_point,current_arrange); //不考虑 order项
                double tmp_val= Obj(data_ordered,tmp_arr);
                if (tmp_val<min){
                    min=tmp_val;
                    min_arr=tmp_arr;
                }
            }

            current_arrange=min_arr;
        }
        return  current_arrange;
    }


    static ARRANGEMENT binary_to_ARR(int num_seg, vector<bool>& binary){
        int series_length= binary.size() / num_seg;

        ARRANGEMENT ret;
        auto order=vector<int>();
        auto l_list=vector<int>();
        for(int i=0; i < num_seg; i++){
            int cont=0;
            for (int j=0;j<series_length;j++){
                int pos=i*series_length+j;
                if (binary.at(pos)){
                    cont++;
                    order.emplace_back(j);
                }
            }
            l_list.emplace_back(cont);
        }

        //重建ARRANGEMENT 的其他信息
        ret.order_binary=binary;
        int curr_start=0;
        for (int i=0;i<l_list.size();i++){
            ret.length.emplace_back(l_list.at(i));
            ret.start.emplace_back(curr_start);
            ret.end.emplace_back(curr_start+l_list.at(i)-1);
            ret.order=order;
            curr_start+=curr_start+l_list.at(i);
        }
        return  ret;
    }

    static  vector<int>  print_path(vector<vector<vector<double>>>& CELL, vector<vector<vector<int>>>& DEV_POINT,vector<vector<vector<int>>>& DEV_BUDGET, int start, int end,int current_budget){
        if(current_budget==1){
            //cout<<"\tstart: "<<start<<"\tend: "<<end<<"\tvalue: "<<CELL.at(start).at(end).at(current_budget)<<endl;
            auto ret= vector<int>();
            ret.emplace_back(end);
            return ret;
        }
        int dev_point=DEV_POINT.at(start).at(end).at(current_budget);
        int dev_budget=DEV_BUDGET.at(start).at(end).at(current_budget);
        auto ret=vector<int>();
        ret=print_path(CELL,DEV_POINT,DEV_BUDGET,start,dev_point,dev_budget);
        auto ret2=print_path(CELL,DEV_POINT,DEV_BUDGET,dev_point+1,end,current_budget-dev_budget);
        for (int i=0;i<ret2.size();i++){
            ret.emplace_back(ret2.at(i));
        }
        return ret;
    }



    static int find_opt_ARR_in_set(vector<ARRANGEMENT>& ARR_set,vector<double>& data){
        double current_min = DOUBLE_MAX_VALUE;
        int idx=-1;
        int size=ARR_set.size();
        for(int i=0;i<size;i++){
            double temp=Obj_unsorted(data,ARR_set.at(i));
            if(temp<current_min){
                current_min = temp;
                idx=i;
            }
        }
        return  idx;
    }



    static int hamming(Point_bool& A, Point_bool &B){
        int ret=0;
        for (int i=0;i<A.X.size();i++){
            if (A.X.at(i)!=B.X.at(i)){
                ret++;
            }
        }
        return ret;
    }

    static double hamming(vector<bool> &A,vector<bool> &B){
        double ret=0;
        for (int i=0;i<A.size();i++){
            if (A.at(i)!=B.at(i)){
                ret++;
            }
        }
        return ret;
    }


    ARRANGEMENT MAP_TO_GIVEN_ARR(vector<ARRANGEMENT>& ARR_set,vector<bool>& binary){
        double current_min = INT_MAX*100.0;
        int ret=-1;
        for(int i=0;i<ARR_set.size();i++){
            double temp=hamming(ARR_set.at(i).order_binary, binary);
            if(temp<current_min){
                current_min = temp;
                ret=i;
            }
        }
        return  ARR_set.at(ret);
    }


//O(n^2 k)
    static double loss_OBJ(vector<Point_ARR>& Point_Set, vector<vector<double>>& dataset, vector<Point_ARR>& centroid){
        double new_OBJ=0;
        for(int i=0; i < Point_Set.size(); i++){ //O(nd)
            new_OBJ+=Obj_unsorted(dataset.at(i), centroid.at(Point_Set.at(i).cluster).ARR); //O(d)
        }
        return  new_OBJ;
    }




    static void order_to_binary(ARRANGEMENT& ARR){
        int series_length=ARR.order.size();
        int segment_number=ARR.end.size();
        ARR.order_binary=vector<bool>(segment_number * series_length, false);

        for(int i=0; i < segment_number - 1; i++){
            int start_pos=ARR.start.at(i);
            int end_pos=ARR.end.at(i)+1;//不含
            for (int j=start_pos;j<end_pos;j++){
                int pos=i*series_length+ARR.order.at(j);
                ARR.order_binary.at(pos)=true;
            }
        }


        return;
    }



};











#endif //WEIGHTED_OBJ_H
