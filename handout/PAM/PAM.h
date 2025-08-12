//使用PAM算法需要include 的文件，包含诸多PAM的实现
#include "globals.h"
#include "PAM_CORE.h"
#include "ORDER_FUNCS.h"
#ifndef WEIGHTED_PAM_H
#define WEIGHTED_PAM_H


//SWAP 函数 效率较低
void PAMALG::PAM_SWAP_SLOW(vector<Point_ARR>& Point_Set, vector<vector<double>>& dataset, vector<Point_ARR>&centroid, vector<Point_ARR>& old_centroid, Dist_chache& CACHE, int times, double init_sse){
    int count_=0;
    while(count_ < times){
        double min_cost=PAMALG::refresh_centers_limited_change( Point_Set,dataset, centroid,old_centroid,CACHE);//O(nk)
        //min_cost=loss_OBJ(Point_Set, dataset, centroid); //O(nd)
        auto  init_this_round=min_cost;
        int min_center_index=-1; int min_data_index=-1;
        double diff=-1;

        //考虑每个可能的
        for (int i=0;i<centroid.size();i++){ //O(n^2 d k^2)
            //cout<<i<<" "<<endl;
            for (int j=0;j<Point_Set.size();j++){ //O(n^2 dk)
                //考虑交换两者之后的距离收益
                auto tmp_centr=centroid; tmp_centr.erase(tmp_centr.begin() + i); tmp_centr.emplace_back(Point_Set.at(j));
                double current_cost=PAMALG::refresh_centers_limited_change( Point_Set,dataset, tmp_centr,old_centroid,CACHE);
                //double current_cost2=calculate_1st_centers( Point_Set,dataset, tmp_centr,old_centroid);//O(ndk)


                //current_cost=loss_OBJ(Point_Set, dataset, tmp_centr); //O(nd)
                if (current_cost<min_cost){
                    min_cost=current_cost;
                    min_center_index=i;
                    min_data_index=j;
                    diff= init_this_round - current_cost; //提升值
                }
            }
        }

        //此时已经没有提高价值
        if (diff<=0.1){
            cout<<"the circle end by the greedy method does not improves the quality at round: "<<count_<<endl;
            break;
        }
        else{
            centroid.erase(centroid.begin() + min_center_index);
            centroid.emplace_back(Point_Set.at(min_data_index));
            double cost1= calculate_1st_centers(Point_Set, dataset, centroid, old_centroid); //O(ndk)
            if (min_cost!=cost1) cout<<"fuck"<<endl;

            cout << "swap : " << cost1/ init_sse << "\t";
        }
        count_++;
        if ((diff<= 0.001*init_sse))   {
            cout<<"the circle end by the greedy method does not improves the quality at round: "<<count_<<endl;
            break;
        }
        if (count_>=times) cout<<"\n the circle end because the rounds are gone \t"<<endl;
    }
}


//更新所有的点的中心,将更新Point set 的部分,并且顺便计算损失函数
double PAMALG::calculate_1st_centers(vector<Point_ARR>& Point_Set, vector<vector<double>>& dataset, vector<Point_ARR>& centroid, vector<Point_ARR>& old_centroid){
    //更新聚类中心old_centroid
    double time0=clock();
    old_centroid=centroid;
    auto size=Point_Set.size();
    for(int i=0; i < size; i++){ //O(ndk)
        //if (i==8636){
        //    cout<<endl;
        //}

        double current_min = 1e20;
        for(int j=0;j<centroid.size();j++){ //O(nk)
            double temp=ARRA::Obj_unsorted(dataset.at(i),centroid.at(j).ARR); //O(d)
            if(temp<current_min){
                current_min = temp;
                Point_Set.at(i).cluster = j;
                Point_Set.at(i).dist_to_center=current_min;
            }
        }
    }


    // auto p=Point_Set.at(8636);

    double new_OBJ=0;

    for(int i=0; i < size; i++){ //O(n)
        new_OBJ+=Point_Set.at(i).dist_to_center;
    }




    return  new_OBJ;
}






#endif //WEIGHTED_PAM_H
