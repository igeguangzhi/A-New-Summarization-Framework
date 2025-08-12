//
// PAM 算法核心函数
//

#ifndef WEIGHTED_PAM_CORE_H
#define WEIGHTED_PAM_CORE_H
#include "globals.h"
#include "DIST_CACHE.h" //距离缓冲数据结构
#include "ORDER_FUNCS.h"
#include "ARRA.h"



class PAMALG{
public:
     //最多进行time次聚类迭代
    static vector<ARRANGEMENT> PAM(vector<vector<double>>&dataset, int k, int times,int index_cost){
        if (dataset.size()>=10*1000) {
            cout<<"the data size is too big for tradational PAM"<<endl;
        }
        auto size =dataset.size();

        //I 计算最好的arrangement, 只有这个函数里面的点需要如此计算  time: O(ndb) space:O(nb+nd)
        auto Point_Set=vector<Point_ARR>(); Point_Set.reserve(size);
        for (int id=0; id <size; id++){ //O(ndb)
            auto ARR= ARRA::get_arrangement_GREEDY_DEEP_OPT_FIX(dataset.at(id), index_cost);
            Point_Set.emplace_back(PP(ARR, -1, id));
        }
        vector<Point_ARR> centroid;    vector<Point_ARR> old_centroid;

        //
        bool flag_random_or_greedy_init=true;
        if (flag_random_or_greedy_init){
            for (int i=0;i<k;i++){
                long long cen = (float)rand() / ((float)(RAND_MAX)+1) * Point_Set.size();
                centroid.emplace_back(Point_Set.at(cen));
            }
        }
        double init_sse= calculate_1st_centers(Point_Set, dataset, centroid, old_centroid); //O(ndk);
        double time0=clock();
        auto CACHE=Dist_chache(dataset.size()); //II缓存距离矩阵，理论上计算每个距离需要O(d) 时间，而整个距离矩阵里面有O(n^2) 个元素
        cout<<clock()-time0<<endl;


        //auto p=Point_Set.at(8636);

        //II贪心法 bulid time: O(n^2k)
        auto current_centroid=vector<Point_ARR>();
        for (int i=0;i<k;i++){//每次选择一个
            double min_cost=1e20;
            int min_index=-1;
            for (int j=0;j<size;j++){ // O(n^2k)
                auto tmp_centroid=current_centroid; tmp_centroid.emplace_back(Point_Set.at(j)); // the last is new
                double  current_cost=refresh_centers_limited_change( Point_Set, dataset, tmp_centroid,  old_centroid,CACHE ); //当前方法平均每次需要计算n次距离 O(nk)
                if (current_cost<min_cost){
                    min_cost=current_cost;
                    min_index=j;
                }
            }
            current_centroid.emplace_back(Point_Set.at(min_index));
        }
        centroid=current_centroid;

        //评价bulid 阶段的效果
        calculate_1st_centers(Point_Set, dataset, centroid, old_centroid); //O(ndk)
        cout << "Bulid sse: " << ARRA::loss_OBJ(Point_Set, dataset, centroid) / init_sse <<"\t";

        double time1=clock();

        FAST_SWAP(Point_Set, dataset, centroid, old_centroid, CACHE, times, init_sse);


        double time2=clock();
        cout<<(time1-time0)/CLOCKS_PER_SEC<<"s\t"<<(time2-time1)/CLOCKS_PER_SEC<<"s"<<endl;

        calculate_1st_centers(Point_Set, dataset, centroid, old_centroid); //O(ndk)
        cout << "Final :" << ARRA::loss_OBJ(Point_Set, dataset, centroid) / init_sse << endl;

        vector<ARRANGEMENT> ret= vector<ARRANGEMENT>();
        for (int i=0;i<centroid.size();i++){
            ret.emplace_back(centroid.at(i).ARR);
        }
        return ret;
    }


    static long long max_budeget(int current_budget, int data_size){
        if (current_budget>=0.2*data_size) {
            cout << current_budget << "time_budget_factor too big for ARR_set_" << endl;
            current_budget = 0.2 * data_size;
        }
        return  current_budget;
    }

    static long long max_budeget( int data_size){
        return  0.2*data_size;
    }


    static void compare_centroids(vector<Point_ARR>& new_centroid, vector<Point_ARR>& old_centroid, vector<int>& new_centroid_index, vector<int>& old_to_new_centorid_index){

        //根据中心点id求出原来和现在聚类中心的对应关系
        set<int> old_set;    set<int> new_set;
        for (auto point: old_centroid){
            old_set.insert(point.id);
        }
        for (auto point: new_centroid){
            new_set.insert(point.id);
        }

        vector<int> new_centroid_id=vector<int>(); set<int> C_new;
        set_difference(new_set.begin(),new_set.end(),old_set.begin(),old_set.end(), inserter(C_new,C_new.begin()));
        new_centroid_id.assign(C_new.begin(), C_new.end());

        for (auto id:new_centroid_id){
            int new_cluster_idx=-1;
            for (int i=0;i<new_centroid.size();i++){
                if (new_centroid[i].id==id){
                    new_cluster_idx=i;
                }
            }
            new_centroid_index.emplace_back(new_cluster_idx);
        }

        //计算老的cluster索引到新cluster索引的变化
        for (int i=0;i<old_centroid.size();i++){
            int new_cluster_idx=-1;
            for (int j=0;j<new_centroid.size();j++){
                if (new_centroid[j].id==old_centroid[i].id){
                    new_cluster_idx=j;
                }
            }
            old_to_new_centorid_index.emplace_back(new_cluster_idx);
        }
        return;
    }



    static double refresh_centers_limited_change(vector<Point_ARR>& Point_Set, vector<vector<double>>& dataset, vector<Point_ARR>& new_centroid, vector<Point_ARR>& old_centroid, Dist_chache& CACHE){

        double  time0=clock();
        //比较两个中心点之间的差异
        vector<int> invalid_centroid_index; vector<int> new_centroid_index; vector<int> old_to_new_centriod_index;
        compare_centroids(new_centroid, old_centroid, new_centroid_index, old_to_new_centriod_index);
        auto data_size=Point_Set.size();
        auto new_centroid_size=new_centroid.size();

        //对于没有被删除失效聚类中心标签的元素，只需要考察该元素和现有最小距离的差距即可
        for(int i=0; i < data_size; i++){ //O(nk)


            Point_Set.at(i).cluster=old_to_new_centriod_index.at(Point_Set[i].cluster);
            if (Point_Set[i].cluster==-1){
                double current_min = 1e20;
                for(size_t j=0; j < new_centroid_size; j++){
                    double temp= CACHE.cached_Obj_unsorted_by_id(dataset.at(i), i, new_centroid[j]); //O(1)
                    if(temp<current_min){
                        current_min = temp;
                        Point_Set[i].cluster = j;
                        Point_Set[i].dist_to_center=current_min;
                    }
                }
            }else{//原中心点存在，但是新的中心点可能更好
                for(int _index:new_centroid_index){ //O(n)
                    double temp= CACHE.cached_Obj_unsorted_by_id(dataset.at(i), i, new_centroid.at(_index));
                    if(temp<Point_Set[i].dist_to_center){
                        Point_Set[i].dist_to_center = temp;
                        Point_Set[i].cluster = _index;
                    }
                }
            }
        }

        double new_OBJ=0;
        for(int i=0; i < Point_Set.size(); i++){ //O(n)
            new_OBJ+=Point_Set.at(i).dist_to_center;
        }



        old_centroid=new_centroid;
        //cout<< "FAST refresh in " <<clock()-time0<<"ms"<<endl;
        return  new_OBJ;
    }


    //高效SWAP函数，通过扩展中心点的方式加快计算
    static void FAST_SWAP(vector<Point_ARR>& Point_Set, vector<vector<double>>& dataset, vector<Point_ARR>&centroid, vector<Point_ARR>& old_centroid, Dist_chache& CACHE, int times, double init_sse){
        int count_=0;

        get_1st_and_2nd_centers(Point_Set, dataset, centroid, CACHE);//维护数据结构,初始化数据的第二聚类中心资料
        old_centroid=centroid;
        while(count_ < times){
            int min_center_index=-1; int min_data_index=-1;
            int k=centroid.size(); auto size=Point_Set.size();
            double delat_opt=1e10;

            vector <double> removeal_loss=vector<double>(k,0);
            for (int i=0;i<size;i++){
                int index=Point_Set.at(i).cluster;
                removeal_loss.at(index)+=Point_Set[i].dist_to_center_2nd-Point_Set[i].dist_to_center;
            }

            for (size_t i=0;i<size;i++){ //目标中心点
                vector<double> delta_Matrix=removeal_loss; // 变换矩阵
                double delat_base=0;
                for(size_t j=0;j<size;j++){ //被考虑点
                    double dist= CACHE.cached_Obj_unsorted_by_id(dataset.at(j), j, Point_Set.at(i));
                    if (dist<Point_Set.at(j).dist_to_center){
                        delat_base+=dist-Point_Set[j].dist_to_center; //定义为增量
                        int index=Point_Set[j].cluster;
                        delta_Matrix.at(index)+=Point_Set[j].dist_to_center-Point_Set[j].dist_to_center_2nd;
                    }
                    else if (dist<Point_Set[j].dist_to_center_2nd){
                        int index=Point_Set[j].cluster;
                        delta_Matrix.at(index)+=dist-Point_Set[j].dist_to_center_2nd;
                    }
                }
                auto index= min_element(delta_Matrix.begin(),delta_Matrix.end())-delta_Matrix.begin();
                double current_best_delta=delta_Matrix.at(index)+delat_base;
                if (current_best_delta<delat_opt){
                    delat_opt=current_best_delta;
                    min_center_index=index;
                    min_data_index=i;
                }
            }
            double diff =-delat_opt;
            if (diff<=0.1 ){
                cout<<"the circle end by the greedy method does not improves the quality at round: "<<count_<<endl;
                break;
            }
            else{
                centroid.erase(centroid.begin() + min_center_index);
                centroid.emplace_back(Point_Set.at(min_data_index));
                double cost_after= get_1st_and_2nd_centers(Point_Set, dataset, centroid,  CACHE);
                old_centroid=centroid;
                cout << "swap : " <<cost_after/init_sse<<" \\DELTA "<<diff<<" "<<min_center_index<<"<->"<<min_data_index << "\t";
            }
            count_++;
            if ((diff<= 0.001*init_sse))   {
                cout<<endl;
                cout<<"the circle end by the greedy method does not improves the quality at round: "<<count_<<endl;
                break;
            }
            if (count_>=times) cout<<"\n the circle end because the rounds are gone \t"<<endl;
        }
    }


    static double get_1st_and_2nd_centers(vector<Point_ARR>& Point_Set, vector<vector<double>>& dataset, vector<Point_ARR>& centroid,  Dist_chache& CACHE){
        double time0=clock();
        int centroid_size= centroid.size();
        for(int i=0; i < Point_Set.size(); i++){
            double current_min_2nd = 1e20;
            double current_min_1st=1e20;
            for(int j=0;j<centroid_size;j++){
                double temp= CACHE.cached_Obj_unsorted_by_id(dataset.at(i), i, centroid.at(j));
                if(temp<current_min_2nd){
                    current_min_2nd = temp;
                    Point_Set.at(i).cluster_2nd = j;
                    Point_Set[i].dist_to_center_2nd=current_min_2nd;

                    if (current_min_2nd<current_min_1st){ //第一近邻点
                        swap(current_min_1st,current_min_2nd);
                        swap(Point_Set[i].cluster,Point_Set[i].cluster_2nd);
                        swap(Point_Set[i].dist_to_center,Point_Set[i].dist_to_center_2nd);
                    }

                }
            }
        }

        double new_OBJ=0;
        for(int i=0; i < Point_Set.size(); i++){ //O(n)
            new_OBJ+=Point_Set[i].dist_to_center;
        }

        return  new_OBJ;
    }



    static vector<ARRANGEMENT> MASS_PAM( vector<vector<double>>&dataset, int k, int times, int index_cost,int time_budget_factor= -1){
        auto size=dataset.size();

        if (time_budget_factor==-1){
            time_budget_factor=2*floor(sqrt(k*dataset.size())+10*k);// >=15
            cout<<"time_budget_factor not set manually, set to  "<<time_budget_factor<<endl;
        }
        time_budget_factor=max_budeget(time_budget_factor,dataset.size());


        auto Point_Set=vector<Point_ARR>(); Point_Set.reserve(size);
        for (int id=0; id <size;id++){ //O(ndb)
            Point_Set.emplace_back(PP(-1, id));
        }
        vector<Point_ARR> centroid;    vector<Point_ARR> old_centroid;

        bool flag_random_or_greedy_init=true;
        if (flag_random_or_greedy_init){
            for (int i=0;i<k;i++){
                long long cen = (float)rand() / ((float)(RAND_MAX)+1) * Point_Set.size();
                Point_Set.at(cen).ARR= ARRA::get_arrangement_FIXED_SEGMENTS(dataset.at(cen), index_cost);
                centroid.emplace_back(Point_Set.at(cen));
            }
        }
        double init_sse= calculate_1st_centers(Point_Set, dataset, centroid, old_centroid); //O(ndk); 完全不需要任何cache的操作，时间开销很高
        centroid.clear(); old_centroid.clear();
        double time0=clock();
        auto CACHE=Dist_chache(dataset.size(), max_budeget(dataset.size()));
        vector<int> candidate_list=vector<int>(); candidate_list.reserve(min2(time_budget_factor*10,0.2*size));
        for (int i=0;i<time_budget_factor;i++){
            int selected_id=rand()%dataset.size();
            candidate_list.emplace_back(selected_id);
            Point_Set.at(selected_id).id=candidate_list.size();
            Point_Set.at(selected_id).ARR= ARRA::get_arrangement_FIXED_SEGMENTS(dataset.at(selected_id), index_cost);
        }

        for (int i=0;i<k;i++){
            centroid.emplace_back(Point_Set.at(candidate_list.at(i)));
        }
        calculate_1st_centers(Point_Set, dataset, centroid, old_centroid);


        auto current_centroid=vector<Point_ARR>();
        for (int i=0;i<k;i++){
            double min_cost=1e20;
            int min_index=-1;
            for (int j:candidate_list){
                auto tmp_centroid=current_centroid; tmp_centroid.emplace_back(Point_Set.at(j));

                double current_cost=  refresh_centers_limited_change( Point_Set,dataset, tmp_centroid,old_centroid,CACHE); //O(nk)
                if (current_cost<min_cost){
                    min_cost=current_cost;
                    min_index=j;
                }
            }
            current_centroid.emplace_back(Point_Set.at(min_index));
        }
        centroid=current_centroid;

        calculate_1st_centers(Point_Set, dataset, centroid, old_centroid);
        cout << "Bulid sse: " << ARRA::loss_OBJ(Point_Set, dataset, centroid) / init_sse <<"\t";

        double time1=clock();


        MASS_FAST_SWAP(Point_Set,  dataset,  centroid, old_centroid,  CACHE,  times, init_sse,time_budget_factor/2,candidate_list,index_cost);


        double time2=clock();
        cout<<(time1-time0)/CLOCKS_PER_SEC<<"s\t"<<(time2-time1)/CLOCKS_PER_SEC<<"s"<<endl;

        calculate_1st_centers(Point_Set, dataset, centroid, old_centroid); //O(ndk)
        cout << "Final :" << ARRA::loss_OBJ(Point_Set, dataset, centroid) / init_sse << endl;

        //输出中心点
        vector<ARRANGEMENT> ret= vector<ARRANGEMENT>();
        for (int i=0;i<centroid.size();i++){
            ret.emplace_back(centroid.at(i).ARR);
        }
        return ret;
    }


    static void MASS_FAST_SWAP(vector<Point_ARR>& Point_Set, vector<vector<double>>& dataset, vector<Point_ARR>&centroid, vector<Point_ARR>& old_centroid, Dist_chache& CACHE, int times, double init_sse, int time_budget_factor, vector<int> candidate_list, int index_cost){
        int count_=0; int k=centroid.size(); int size=Point_Set.size();

        get_1st_and_2nd_centers(Point_Set, dataset,centroid , CACHE);
        old_centroid=centroid;
        while(count_ < times){
            for (int i=0;i<time_budget_factor;i++){
                int selected_id=rand()%size;
                if(candidate_list.size()>= max_budeget(size))  break;
                Point_Set.at(selected_id).id=candidate_list.size();
                Point_Set.at(selected_id).ARR= ARRA::get_arrangement_FIXED_SEGMENTS(dataset.at(selected_id),
                                                                                    index_cost);
                candidate_list.emplace_back(selected_id);
            }

            int min_center_index=-1; int min_data_index=-1;

            double delat_opt=1e10;

            vector <double> removeal_loss=vector<double>(k,0);
            for (int i=0;i<size;i++){
                int index=Point_Set.at(i).cluster;
                removeal_loss.at(index)+=Point_Set[i].dist_to_center_2nd-Point_Set[i].dist_to_center;
            }

            for (int  i:candidate_list){ //目标中心点
                vector<double> delta_Matrix=removeal_loss; // 变换矩阵
                double delat_base=0;
                for(size_t j=0;j<size;j++){ //被考虑点
                    double dist= CACHE.cached_Obj_unsorted_by_id(dataset.at(j), j, Point_Set.at(i));
                    if (dist<Point_Set.at(j).dist_to_center){
                        delat_base+=dist-Point_Set[j].dist_to_center; //定义为增量
                        int index=Point_Set[j].cluster;
                        delta_Matrix.at(index)+=Point_Set[j].dist_to_center-Point_Set[j].dist_to_center_2nd;
                    }
                    else if (dist<Point_Set[j].dist_to_center_2nd){
                        int index=Point_Set[j].cluster;
                        delta_Matrix.at(index)+=dist-Point_Set[j].dist_to_center_2nd;
                    }
                }
                auto index= min_element(delta_Matrix.begin(),delta_Matrix.end())-delta_Matrix.begin();
                double current_best_delta=delta_Matrix.at(index)+delat_base;
                if (current_best_delta<delat_opt){
                    delat_opt=current_best_delta;
                    min_center_index=index;
                    min_data_index=i;
                }
            }


            double diff =-delat_opt;
            if (diff<=0.1){
                cout<<"the circle end by the greedy method does not improves the quality at round: "<<count_<<endl;
                break;
            }
            else{
                centroid.erase(centroid.begin() + min_center_index);
                centroid.emplace_back(Point_Set.at(min_data_index));
                double cost_after= get_1st_and_2nd_centers(Point_Set, dataset, centroid,  CACHE);//维护数据结构
                old_centroid=centroid;
                if (false){ //DEBUG
                    double cost1= calculate_1st_centers(Point_Set, dataset, centroid, old_centroid);
                    if (cost_after != cost1) {
                        exit(-1);
                        cout<<"fuck"<<endl;
                    }
                }


                cout << "swap : " <<cost_after/init_sse<<" \\DELTA "<<diff<<" "<<min_center_index<<"<->"<<min_data_index << "\t";
            }
            count_++;
            if ((diff<= 0.0001*init_sse))   {
                cout<<endl;
                cout<<"the circle end by the greedy method does not improves the quality at round: "<<count_<<endl;
                break;
            }
            if (count_>=times) cout<<"\n the circle end because the rounds are gone \t"<<endl;
        }
    }


    static double calculate_1st_centers(vector<Point_ARR>& Point_Set, vector<vector<double>>& dataset, vector<Point_ARR>& centroid, vector<Point_ARR>& old_centroid);
    static void PAM_SWAP_SLOW(vector<Point_ARR>& Point_Set, vector<vector<double>>& dataset, vector<Point_ARR>&centroid, vector<Point_ARR>& old_centroid, Dist_chache& CACHE, int times, double init_sse);
};

#endif //WEIGHTED_PAM_CORE_H
