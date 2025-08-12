//
// Created by DELL on 2024/9/15.
//

#include "globals.h"
#include "DynamicSplit/IndexBulider.h"
#include "DynamicSplit/IndexExactSearcher.h"
#include "DynamicSplit/IndexApproxSearcher.h"
#include "DynamicSplit//BruteForceSearcher.h"
#include "../DataGenerator.h"
#include "TightnessTestor.h"
#include "CZMExactSearcher.h"
#include "MYNode.h"




void print_system_info(){
    cout<<"######################################SETTINGS#####################################"<<endl;
    cout<<"\tthe separator of file system is: "<<File_Separator<<endl;
    cout<<"\tshort:" <<sizeof(short)<<" int:"<< sizeof(int)<<" long:"<< sizeof(long)<<" long long:"<< sizeof( long long)<<" float:"<< sizeof(float)<<" double:"<< sizeof(double)<<endl;
    cout << "\tts_count:" << global_ts_count << " global_ts_length:" << global_ts_length << " global_query_count:" << global_query_count << endl;
    cout<<"my_flag: "<<flag_my_method<<endl;
    cout<<"###################################SETTINGS OVER###################################"<<endl;
}

void setglobalval(long long ts_count,long long ts_length) {
    //GOODLog.open_ascii_append();
    //BADLog.open_ascii_append();
    nodeSegmentSplitPolicies.at(0) = new MeanNodeSegmentSplitPolicy();
    nodeSegmentSplitPolicies.at(1) = new StdevNodeSegmentSplitPolicy();
    //global_ts_count=10*1024*1024; //40G 20M series
    global_ts_count = ts_count;
    global_ts_length = ts_length;
    global_query_count = 100;
    GlobalNodeID = 0;
    average_rank = 0;
    current_cnt = 0;
    true_min_pos = vector<long long>(global_query_count);
    sum_tightness_propsed = 0;
    sum_tigntness_baseline = 0;
    dist_count = 0;
    sum_base_dist_2 = 0;
    sum_dist_2 = 0;
    sum_totalOBJ_func = 0;
    sum_baseline_obj = 0;
    sum_real_dist_2 = 0;
    engine.seed(0);
    global_advnaced_tree_purn_count = 0;
    global_sax_purn_count = 0;
    global_my_final_count = 0;
    we_are_better_count = 0;
    sum_min_obj = 0;
    sum_my_min_tlb = 0;
    sum_base_min_tlb = 0;
    imporved_dist_count = 0;
    pride_count = 0;
    byte_used = 0;
    global_base_purn_count=0;
    flag_my_method= true;
    t_80=0;
    f_80=0;
    srand(0);

    t_90=0;
    f_90=0;
    t_less=0;
    f_less=0;

    global_list = vector<vector<vector<double>>>();


    int avgLegnth = global_ts_length / global_sax_length;
    global_sax_points = vector<short>(global_sax_length);
    for (int i = 0; i < global_sax_points.size(); i++) {
        global_sax_points[i] = (short) ((i + 1) * avgLegnth);
    }

    global_sax_points[global_sax_points.size() - 1] = (short) global_ts_length;


    int avgLegnth2 = global_ts_length / global_short_sax_length;
    global_short_sax_points = vector<short>(global_short_sax_length);
    for (int i = 0; i < global_short_sax_points.size(); i++) {
        global_short_sax_points[i] = (short) ((i + 1) * avgLegnth2);
    }

    global_short_sax_points[global_short_sax_points.size() - 1] = (short) global_ts_length;

    int avgLegnth3 = global_ts_length / global_sax_length;
    avgLegnth3 += avgLegnth3 / 2 / global_sax_length;
    global_secondary_sax_points = vector<short>(global_sax_length);
    for (int i = 0; i < global_secondary_sax_points.size(); i++) {
        global_secondary_sax_points[i] = (short) ((i + 1) * avgLegnth3);
    }
    global_secondary_sax_points[global_secondary_sax_points.size() - 1] = (short) global_ts_length;

    int k = global_sax_length / global_short_sax_length;
    global_secondary_short_sax_points = vector<short>(global_short_sax_length);
    for (int i = 0; i < global_secondary_short_sax_points.size(); i++) {
        global_secondary_short_sax_points[i] = global_secondary_sax_points.at(k * i);
    }
    print_system_info();

}

void clear_memory(){
    //GOODLog.safe_close();
   // BADLog.safe_close();
    delete nodeSegmentSplitPolicies.at(0);
    delete nodeSegmentSplitPolicies.at(1);
}

int main (int argc, char ** agrv){
    setglobalval(10*1024*1024,256);//全局变量，基本上就是生产多少就用多少
    // argc=6; //生产数据
   // argc=5; //建立//
  // argc=3; //查询
   argc=1; //测试tightness
    //char arg= char[5][10];
    //argc =7 ; //画图
   // argc=233; //其他 ,其实也是画图


    if(argc==7){
        vector<string> names={"ACSF1", "Adiac", "AllGestureWiimoteX", "AllGestureWiimoteY", "AllGestureWiimoteZ", "ArrowHead", "Beef", "BeetleFly", "BirdChicken", "BME", "Car", "CBF", "Chinatown", "ChlorineConcentration", "CinCECGTorso", "Coffee", "Computers", "CricketX", "CricketY", "CricketZ", "Crop", "DiatomSizeReduction", "DistalPhalanxOutlineAgeGroup", "DistalPhalanxOutlineCorrect", "DistalPhalanxTW", "DodgerLoopDay", "DodgerLoopGame", "DodgerLoopWeekend", "Earthquakes", "ECG200", "ECG5000", "ECGFiveDays", "ElectricDevices", "EOGHorizontalSignal", "EOGVerticalSignal", "EthanolLevel", "FaceAll", "FaceFour", "FacesUCR", "FiftyWords", "Fish", "FordA", "FordB", "FreezerRegularTrain", "FreezerSmallTrain", "Fungi", "GestureMidAirD1", "GestureMidAirD2", "GestureMidAirD3", "GesturePebbleZ1", "GesturePebbleZ2", "GunPoint", "GunPointAgeSpan", "GunPointMaleVersusFemale", "GunPointOldVersusYoung", "Ham", "HandOutlines", "Haptics", "Herring", "HouseTwenty", "InlineSkate", "InsectEPGRegularTrain", "InsectEPGSmallTrain", "InsectWingbeatSound", "ItalyPowerDemand", "LargeKitchenAppliances", "Lightning2", "Lightning7", "Mallat", "Meat", "MedicalImages", "MelbournePedestrian", "MiddlePhalanxOutlineAgeGroup", "MiddlePhalanxOutlineCorrect", "MiddlePhalanxTW", "MixedShapesRegularTrain", "MixedShapesSmallTrain", "MoteStrain", "NonInvasiveFetalECGThorax1", "NonInvasiveFetalECGThorax2", "OliveOil", "OSULeaf", "PhalangesOutlinesCorrect", "Phoneme", "PickupGestureWiimoteZ", "PigAirwayPressure", "PigArtPressure", "PigCVP", "PLAID", "Plane", "PowerCons", "ProximalPhalanxOutlineAgeGroup", "ProximalPhalanxOutlineCorrect", "ProximalPhalanxTW", "RefrigerationDevices", "Rock", "ScreenType", "SemgHandGenderCh2", "SemgHandMovementCh2", "SemgHandSubjectCh2", "ShakeGestureWiimoteZ", "ShapeletSim", "ShapesAll", "SmallKitchenAppliances", "SmoothSubspace", "SonyAIBORobotSurface1", "SonyAIBORobotSurface2", "StarLightCurves", "Strawberry", "SwedishLeaf", "Symbols", "SyntheticControl", "ToeSegmentation1", "ToeSegmentation2", "Trace", "TwoLeadECG", "TwoPatterns", "UMD", "UWaveGestureLibraryAll", "UWaveGestureLibraryX", "UWaveGestureLibraryY", "UWaveGestureLibraryZ", "Wafer", "Wine", "WordSynonyms", "Worms", "WormsTwoClass", "Yoga"};
        auto Base_path=R"(C:/Users/admin/Desktop/A2/code3/cmake-build-debug/output_UCR_2018/)";
        for (int i=0;i<names.size();i++) {
            //
            //if (i!=9) continue;
            vector<int>importanct={1,5,9,16,17,18,21,29,39,40,46,47,51,52,53,54,57,60,62,75,76,77,81,85,96,102,107,109,110,114,119,120,121,124,127};
            vector<int> no_is_used={25,26,27,28,37,58,59,66,67,69,84,87,94,100,101,112,123};

            // if (find(importanct.begin(),importanct.end(),i)==importanct.end())  continue;
            //if (find(no_is_used.begin(),no_is_used.end(),i)==no_is_used.end())  continue;
            vector<int> current_fcous={1,21,52,53,54,57,72,73,74,82,85,89,91,93,94,107,110,127};
            // if (find(current_fcous.begin(),current_fcous.end(),i)==current_fcous.end())  continue;

            auto path = Base_path + names.at(i) + ".txt";
            auto lines = TIGHTNESSTESTER:: read_text_matrix((char *) path.data());
            int  length=lines.at(0).size();
            int cnt=lines.size();
            if (length<128) continue;
            if (cnt<200) continue;
            cout << i << " read " << path << " #instances:" << cnt << " #length:" <<length << endl;
            TIGHTNESSTESTER::draw_picture( lines,16);
            TIGHTNESSTESTER::draw_picture( lines,8);
            TIGHTNESSTESTER::draw_picture( lines,4);
        }
    }

    //静态变量初始化

    if (argc==1){
        if (false){
            for(int i=4;i<32;i++) {
                int base_seg = i;
                int more_seg = i / 8;
                if (more_seg < 1) more_seg = 1;
                int seed = rand();
                cout << "base_seg: " << base_seg << " more_seg: " << more_seg << " seed: " << seed << endl;
                TIGHTNESSTESTER::exec(base_seg, more_seg, seed);

            }
        }
        vector<string> names={"ACSF1", "Adiac", "AllGestureWiimoteX", "AllGestureWiimoteY", "AllGestureWiimoteZ", "ArrowHead", "Beef", "BeetleFly", "BirdChicken", "BME", "Car", "CBF", "Chinatown", "ChlorineConcentration", "CinCECGTorso", "Coffee", "Computers", "CricketX", "CricketY", "CricketZ", "Crop", "DiatomSizeReduction", "DistalPhalanxOutlineAgeGroup", "DistalPhalanxOutlineCorrect", "DistalPhalanxTW", "DodgerLoopDay", "DodgerLoopGame", "DodgerLoopWeekend", "Earthquakes", "ECG200", "ECG5000", "ECGFiveDays", "ElectricDevices", "EOGHorizontalSignal", "EOGVerticalSignal", "EthanolLevel", "FaceAll", "FaceFour", "FacesUCR", "FiftyWords", "Fish", "FordA", "FordB", "FreezerRegularTrain", "FreezerSmallTrain", "Fungi", "GestureMidAirD1", "GestureMidAirD2", "GestureMidAirD3", "GesturePebbleZ1", "GesturePebbleZ2", "GunPoint", "GunPointAgeSpan", "GunPointMaleVersusFemale", "GunPointOldVersusYoung", "Ham", "HandOutlines", "Haptics", "Herring", "HouseTwenty", "InlineSkate", "InsectEPGRegularTrain", "InsectEPGSmallTrain", "InsectWingbeatSound", "ItalyPowerDemand", "LargeKitchenAppliances", "Lightning2", "Lightning7", "Mallat", "Meat", "MedicalImages", "MelbournePedestrian", "MiddlePhalanxOutlineAgeGroup", "MiddlePhalanxOutlineCorrect", "MiddlePhalanxTW", "MixedShapesRegularTrain", "MixedShapesSmallTrain", "MoteStrain", "NonInvasiveFetalECGThorax1", "NonInvasiveFetalECGThorax2", "OliveOil", "OSULeaf", "PhalangesOutlinesCorrect", "Phoneme", "PickupGestureWiimoteZ", "PigAirwayPressure", "PigArtPressure", "PigCVP", "PLAID", "Plane", "PowerCons", "ProximalPhalanxOutlineAgeGroup", "ProximalPhalanxOutlineCorrect", "ProximalPhalanxTW", "RefrigerationDevices", "Rock", "ScreenType", "SemgHandGenderCh2", "SemgHandMovementCh2", "SemgHandSubjectCh2", "ShakeGestureWiimoteZ", "ShapeletSim", "ShapesAll", "SmallKitchenAppliances", "SmoothSubspace", "SonyAIBORobotSurface1", "SonyAIBORobotSurface2", "StarLightCurves", "Strawberry", "SwedishLeaf", "Symbols", "SyntheticControl", "ToeSegmentation1", "ToeSegmentation2", "Trace", "TwoLeadECG", "TwoPatterns", "UMD", "UWaveGestureLibraryAll", "UWaveGestureLibraryX", "UWaveGestureLibraryY", "UWaveGestureLibraryZ", "Wafer", "Wine", "WordSynonyms", "Worms", "WormsTwoClass", "Yoga"};
        auto Base_path=R"(C:/Users/admin/Desktop/A2/code3/cmake-build-debug/output_UCR_2018/)";


        //int index_cost;
        //cin>>index_cost;

        My_timer timer;
        timer.clear();
        timer.suspend();

        int cnttt=0;
        if(true){
            for (int i=0;i<names.size();i++) {



                auto path = Base_path + names.at(i) + ".txt";
                auto lines = TIGHTNESSTESTER:: read_text_matrix((char *) path.data());
                int  length=lines.at(0).size();
                int cnt=lines.size();  cnttt+=lines.size();
                if (length<128) continue;
                //if (length<300) continue;
                if (cnt<200) continue;
                cout << i << " read " << path << " #instances:" << cnt << " #length:" <<length << endl;

                //TIGHTNESSTESTER::calculate_tightness_on_data_set(16,lines);
               // TIGHTNESSTESTER::calculate_tightness_on_data_set(15,lines);
               // TIGHTNESSTESTER::calculate_tightness_on_data_set(8,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set(7,lines);

                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_DP(16,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_DP(15,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_DP(8,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_DP(7,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_DP(4,lines);
               // TIGHTNESSTESTER::calculate_tightness_on_data_set_withEPAA(4,lines);
               // TIGHTNESSTESTER::calculate_tightness_on_data_set_withEPAA(8,lines);
               // TIGHTNESSTESTER::calculate_tightness_on_data_set_withEPAA(16,lines);

                //
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_combined_stragy(16,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_combined_stragy(15,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_combined_stragy(8,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_combined_stragy(7,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_combined_stragy(4,lines);

                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_combined_stragy_test(16,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_combined_stragy_test(15,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_combined_stragy_test(8,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_combined_stragy_test(7,lines);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_combined_stragy_test(4,lines);

              //  TIGHTNESSTESTER::calculate_tightness_on_data_set_with_DP_imp(16,lines);
              //  TIGHTNESSTESTER::calculate_tightness_on_data_set_with_DP_imp(8,lines);
              //  TIGHTNESSTESTER::calculate_tightness_on_data_set_with_DP_imp(4,lines);

              //TIGHTNESSTESTER::calculate_tightness_on_data_set_fast_imp(16,lines);
              //  TIGHTNESSTESTER::calculate_tightness_on_data_set_fast_imp(8,lines);
              //  TIGHTNESSTESTER::calculate_tightness_on_data_set_fast_imp(4,lines);

               // TIGHTNESSTESTER::calculate_tightness_on_data_set_fast_imp_timer(4,lines,timer);
                //TIGHTNESSTESTER::calculate_tightness_on_data_set_with_DP_timer(16,lines,timer);

                TIGHTNESSTESTER::calculate_tightness_on_data_set_withFPAA(4,lines,4);
                TIGHTNESSTESTER::calculate_tightness_on_data_set_withFPAA(8,lines,4);
                TIGHTNESSTESTER::calculate_tightness_on_data_set_withFPAA(16,lines,4);

                /*
                int n=110;
                vector<double> tmp=vector<double>();
                for (int i=0;i<n;i++){
                    tmp.emplace_back(i);
                }

                double mu,sigma;
                calculate_mu_std(&tmp[0],0,tmp.size(),&mu,&sigma);
                double obj1=n*sigma*sigma;
                double mu1=mu;

                calculate_mu_std(&tmp[0],0,tmp.size()-1,&mu,&sigma);
                double obj2=(n-1)*sigma*sigma;
                double mu2=mu;

                calculate_mu_std(&tmp[0],0,tmp.size()-2,&mu,&sigma);
                double obj3=(n-2)*sigma*sigma;
                double mu3=mu;
                double diff1=obj1-obj2;
                //double pre_diff1=1.0*n/(n-1)*pow(mu1-tmp.at(n-1),2);
                double pre_diff1=1.0*(n-1)/(n)*pow(mu2-tmp.at(n-1),2);

                cout<<diff1-pre_diff1<<endl;

                double diff2=obj2-obj3;
                double pre_diff2=1.0*(n-1)/(n-2)*pow(mu2-tmp.at(n-2),2);
                cout<<diff2-pre_diff2<<endl;
*/

                //TIGHTNESSTESTER::exec3( 10, 20,lines);
            }

        }
        cout<<"time consumed"<<timer.getTime()<<endl;
        cout<<"cnt"<<cnttt<<endl;

        //vector<vector<double>>lines;
        //TIGHTNESSTESTER::exec2( 10, 40,lines);
        //TIGHTNESSTESTER::exec3( 10, 40,lines);



    }


    if(argc == 5) {
        cout<<"building index"<<endl;
        if (false) {
            string filename(agrv[1]);
            string dataset_size(agrv[2]);
            string indexPath(agrv[3]);
            string threshold(agrv[4]);
            cout << "#### BUILD ONLY MODE" << endl;
            cout << "Creating index for file: " << filename << endl;
            cout << "Max timeseries per leaf: " << threshold << endl;
            IndexBuilder::mainexec(vector<string>{filename, threshold, "1", dataset_size, indexPath});
        }


        //IndexBuilder::mainexec(vector<string>{"D:/DST_EXP/randomWalk_20M256_idd_normal.win_double_bin", "1000", "1", to_string(global_ts_count), "D:/DST_EXP/INDEX/256RandomWalk"});
        //IndexBuilder::mainexec(vector<string>{"D:/DST_EXP/randomWalk_20M256_random_walk_norm.win_double_bin", "1000", "1", to_string(global_ts_count), "D:/DST_EXP/INDEX/256RandomWalkNORM"});

//

       // IndexBuilder::mainexec(vector<string>{"E:/_2048_20975616.bin", "1000", "1", to_string(global_ts_count), "D:/DST_EXP/INDEX/256IRIS_INDEX"});


       //RANDOM WALK
       if(true){
           setglobalval( 20 * 1024 * 1024,256);
           if (flag_my_method) {
               IndexBuilder::mainexec(vector<string>{"D:/DST_EXP/randomWalk_20M256_random_walk_norm.win_double_bin", "1000", "1", to_string(global_ts_count), "D:/DST_EXP/INDEX/RANDOM_WALK_NEW"});
               //exit(0);
           }
           else {
               IndexBuilder::mainexec(vector<string>{"D:/DST_EXP/randomWalk_20M256_random_walk_norm.win_double_bin", "1000", "1", to_string(global_ts_count), "D:/DST_EXP/INDEX/256RandomWalkNORM_MY_INDEX"});
           };
       }

       //IRIS
       if (true){
           setglobalval( 20 * 1024 * 1024,256);
           if (flag_my_method)  IndexBuilder::mainexec(vector<string>{"E:/_2048_20975616.bin", "1000", "1", to_string(global_ts_count), "D:/DST_EXP/INDEX/IRIS_NEW"});

           else IndexBuilder::mainexec(vector<string>{"E:/_2048_20975616.bin", "1000", "1", to_string(global_ts_count), "D:/DST_EXP/INDEX/256IRIS_INDEX"});
       }

//        setglobalval( 20  * 1024,115);
 //       if (flag_my_method) IndexBuilder::mainexec(vector<string>{"E:/dataset-F-KITSUNE_DATA_SET/TRANSED_SACII_115_31457280_S.bin", "1000", "1", to_string(global_ts_count), "D:\\DST_EXP\\INDEX\\test_kitsun"});

 //       setglobalval( 20 * 1024 * 1024,128);
//if (flag_my_method) IndexBuilder::mainexec(vector<string>{"E:/dataset-E-DEEP1B-attatched-dataset/1milliard.p1.siftbin128_31457280.bin", "1000", "1", to_string(global_ts_count), "D:/DST_EXP/INDEX/test_DEEP"});


      //  exit(0);

        //KITSUNE
       if (true){
           setglobalval( 20 * 1024 * 1024,115);
           if (flag_my_method) IndexBuilder::mainexec(vector<string>{"E:/dataset-F-KITSUNE_DATA_SET/TRANSED_SACII_115_31457280_S.bin", "1000", "1", to_string(global_ts_count), "D:\\DST_EXP\\INDEX\\KITSUNE_NEW"});
            else IndexBuilder::mainexec(vector<string>{"E:/dataset-F-KITSUNE_DATA_SET/TRANSED_SACII_115_31457280_S.bin", "1000", "1", to_string(global_ts_count), "D:\\DST_EXP\\INDEX\\115KITSUNE_INDEX"});
       }

       if (true){
           setglobalval( 20 * 1024 * 1024,128);
           if (flag_my_method) IndexBuilder::mainexec(vector<string>{"E:/dataset-E-DEEP1B-attatched-dataset/1milliard.p1.siftbin128_31457280.bin", "1000", "1", to_string(global_ts_count), "D:/DST_EXP/INDEX/DEEP1BNEW"});
           else IndexBuilder::mainexec(vector<string>{"E:/dataset-E-DEEP1B-attatched-dataset/1milliard.p1.siftbin128_31457280.bin", "1000", "1", to_string(global_ts_count), "D:/DST_EXP/INDEX/128DEEP1B_INDEX"});
       }


    }
    else if(argc == 3) { //查询模式
        if(false){
            string indexPath(agrv[1]);
            string qfilename(agrv[2]);
            cout<<"#### QUERY ONLY MODE"<<endl;
            cout<<"Querying index using file: " << qfilename<<endl;
            IndexExactSearcher::mainexec(vector<string>{qfilename, indexPath});
        }
        vector<vector<double>>lines;
        //TIGHTNESSTESTER::only_use_tree_head(0,lines);


        string query_file_path1="D:/DST_EXP/randomWalk_query256_idd_normal.win_double_bin";
        string query_file_path2="D:/DST_EXP/query_seed_123456_10K_idd_normal.win_double_bin";
        //BruteForceExactSearcher::mainexec(vector<string>{"D:/DST_EXP/randomWalk_20M256_idd_normal.win_double_bin",query_file_path});
        //tree_min_dist=vector<double>();
        //IndexExactSearcher::mainexec(vector<string>{query_file_path1, "D:/DST_EXP/INDEX/256RandomWalk"});
        query_file_path1="D:/DST_EXP/randomWalk_query256_random_walk_norm.win_double_bin";
        query_file_path2="D:/DST_EXP/randomWalk_query256_random_walk_norm.win_double_bin";
        string query_file_path3="E:/_2048_20975616.bin_query";
        //CZMExactSearcher::mainexec(vector<string>{query_file_path1, "D:/DST_EXP/INDEX/256RandomWalkNORM"});
      //  CZMExactSearcher::mainexec(vector<string>{query_file_path1, "D:/DST_EXP/INDEX/256RandomWalkNORM_MY_INDEX"});
       // CZMExactSearcher::mainexec(vector<string>{query_file_path3, "D:/DST_EXP/INDEX/256IRIS_INDEX"});

        //for (int i=0;i<global_query_count;i++){
        //    cout<<tree_min_dist.at(i)<<"\t"<<true_min_dist.at(i)<<"  at:"<<true_min_pos.at(i)<<endl;
        //    if (tree_min_dist.at(i)!=true_min_dist.at(i)){
        //        cout<<"wrong"<<endl;
        //    }
        //}




            //setglobalval( 20 * 1024 * 1024,115);
//CZMExactSearcher::mainexec(vector<string>{"E:\\dataset-F-KITSUNE_DATA_SET\\TRANSED_SACII_115_31457280_s.bin_query", "D:\\DST_EXP\\INDEX\\test_kitsun"});



 //           setglobalval( 20 * 1024 * 1024,128);
//CZMExactSearcher::mainexec(vector<string>{"E:\\dataset-E-DEEP1B-attatched-dataset/1milliard.p1.siftbin128_31457280.bin_query","D:\\DST_EXP\\INDEX\\test_DEEP"});



        //exit(0);



        if (flag_my_method){
            //Kitsune
            if (false){
                setglobalval( 20 * 1024 * 1024,115);
                for (int i=0;i<10;i++){
                    CZMExactSearcher::mainexec(vector<string>{"E:\\dataset-F-KITSUNE_DATA_SET\\TRANSED_SACII_115_31457280_s.bin_query", "D:\\DST_EXP\\INDEX\\KITSUNE_NEW"});
                }
                exit(0);
            }

            //IRIS
            if (false){
                setglobalval( 20 * 1024 * 1024,256);
                for (int i=0;i<10;i++){
                    CZMExactSearcher::mainexec(vector<string>{"E:/_2048_20975616.bin_query", "D:/DST_EXP/INDEX/IRIS_NEW"});
                }
                exit(0);
            }

            //DEEP1B

            if (true){
                setglobalval( 20 * 1024 * 1024,128);
                for (int i=0;i<1;i++){
                    CZMExactSearcher::mainexec(vector<string>{"E:\\dataset-E-DEEP1B-attatched-dataset/1milliard.p1.siftbin128_31457280.bin_query","D:\\DST_EXP\\INDEX\\DEEP1BNEW"});
                }
                exit(0);
            }

            //RANDOM WALK
            if(false){
                setglobalval( 20 * 1024 * 1024,256);
                for (int i=0;i<10;i++){
                    CZMExactSearcher::mainexec(vector<string>{"D:/DST_EXP/randomWalk_query256_random_walk_norm.win_double_bin","D:/DST_EXP/INDEX/RANDOM_WALK_NEW"});
                }
            }
        }

        else{
            //Kitsune
            if (false){
                setglobalval( 20 * 1024 * 1024,115);
                for (int i=0;i<10;i++){
                    CZMExactSearcher::mainexec(vector<string>{"E:\\dataset-F-KITSUNE_DATA_SET\\TRANSED_SACII_115_31457280_s.bin_query", "D:\\DST_EXP\\INDEX\\115KITSUNE_INDEX"});

                }
                exit(0);

            }

            //IRIS
            if (false){
                setglobalval( 20 * 1024 * 1024,256);
                for (int i=0;i<10;i++){
                    CZMExactSearcher::mainexec(vector<string>{"E:/_2048_20975616.bin_query", "D:/DST_EXP/INDEX/256IRIS_INDEX"});
                }
                exit(0);
            }

            //DEEP1B

            if (false){
                setglobalval( 20 * 1024 * 1024,128);
                for (int i=0;i<10;i++){
                    CZMExactSearcher::mainexec(vector<string>{"E:\\dataset-E-DEEP1B-attatched-dataset/1milliard.p1.siftbin128_31457280.bin_query","D:\\DST_EXP\\INDEX\\128DEEP1B_INDEX"});

                }
                exit(0);
            }

            //RANDOM WALK
            if(false){
                setglobalval( 20 * 1024 * 1024,256);
                for (int i=0;i<10;i++){
                    CZMExactSearcher::mainexec(vector<string>{"D:/DST_EXP/randomWalk_query256_random_walk_norm.win_double_bin","D:/DST_EXP/INDEX/256RandomWalkNORM_MY_INDEX"});

                }
                exit(0);
            }
        }







    }
    else if (argc==6){
        string outPutDataPath="D:/DST_EXP/10M256";
        double mean=0;
        double sigma=1;

        //DataGenerator::generate_idd_normal("D:/DST_EXP/Uniform_20M64", global_ts_count, 64, mean, sigma,0);
        //DataGenerator::generate_idd_normal("D:/DST_EXP/Uniform_query64", 10000, 64, mean, sigma,100);
        //DataGenerator::generate_randow_walk("D:/DST_EXP/randomWalk_20M64", global_ts_count, 64, mean, sigma,0);
        //DataGenerator::generate_randow_walk("D:/DST_EXP/randomWalk_query64", 10000, 64, mean, sigma,100);
        //DataGenerator::generate_idd_normal("D:/DST_EXP/Uniform_20M128", global_ts_count, 128, mean, sigma,0);
        //DataGenerator::generate_idd_normal("D:/DST_EXP/Uniform_query128", 10000, 128, mean, sigma,100);
        //DataGenerator::generate_randow_walk("D:/DST_EXP/randomWalk_20M128", global_ts_count, 128, mean, sigma,0);
        //DataGenerator::generate_randow_walk("D:/DST_EXP/randomWalk_query128", 10000, 128, mean, sigma,100);
        //DataGenerator::generate_idd_normal("D:/DST_EXP/Uniform_20M256", global_ts_count, 256, mean, sigma,0);
        //DataGenerator::generate_idd_normal("D:/DST_EXP/Uniform_query256", 10000, 256, mean, sigma,100);
        //DataGenerator::generate_randow_walk("D:/DST_EXP/randomWalk_20M256", global_ts_count, 256, mean, sigma,0);
        //DataGenerator::generate_randow_walk("D:/DST_EXP/randomWalk_query256", 10000, 256, mean, sigma,100);
        //DataGenerator::generate_idd_normal("D:/DST_EXP/Uniform_20M512", global_ts_count, 512, mean, sigma,0);
        //DataGenerator::generate_idd_normal("D:/DST_EXP/Uniform_query512", 10000, 512, mean, sigma,100);
        //DataGenerator::generate_randow_walk("D:/DST_EXP/query_seed_123456_10K", 10000, 256, mean, sigma,123456);
        //DataGenerator::generate_randow_walk("D:/DST_EXP/randomWalk_20M512", global_ts_count, 512, mean, sigma, 0);
        //DataGenerator::generate_randow_walk("D:/DST_EXP/randomWalk_query512", 10000, 512, mean, sigma,100);

      // DataGenerator::generate_randow_walk_normalize("D:/DST_EXP/randomWalk_20M256", global_ts_count, 256, mean, sigma,0);
       // DataGenerator::generate_randow_walk_normalize("D:/DST_EXP/randomWalk_query256", 10000, 256, mean, sigma,100);

       //RANDOM WALK
       if(false){
           DataGenerator::generate_randow_walk_normalize("D:/DST_EXP/randomWalk_20M256", 20*1024*1024+1000, 256, mean, sigma,0);
       }

       //IRIS 数据集
       if (true){
           string input_path="E:\\_2048_20975616";
           string out_path="E:\\_2048_20975616.bin";
           //DataGenerator::trans_ASCII_TO_bin(input_path,out_path,10*1024*1024,256);
           //DataGenerator::trans_ASCII_TO_bin_and_generate_querirs(input_path,out_path,20*1024*1024,256,10000,true);
           DataGenerator::reparie(input_path,out_path,2*1024*1024,256);
       }

       //DEEP1B
       if(false){
           string input_path="E:\\dataset-E-DEEP1B-attatched-dataset\\1milliard.p1.siftbin128_31457280";
           string out_path=input_path+".bin";
           //DataGenerator::trans_ASCII_TO_bin(input_path,out_path,10*1024*1024,256);
           DataGenerator::trans_ASCII_TO_bin_and_generate_querirs(input_path,out_path,20*1024*1024+10000,128,10000);
       }

       //KITSUN
       if (false){
           string input_path="E:\\dataset-F-KITSUNE_DATA_SET\\TRANSED_SACII_115_31457280_s";
           string out_path=input_path+".bin";
           //DataGenerator::trans_ASCII_TO_bin(input_path,out_path,10*1024*1024,256);
           DataGenerator::trans_ASCII_TO_bin_and_generate_querirs(input_path,out_path,20*1024*1024+10000,115,10000);

       }


    }
    else {
        vector<double> ts={-1.0276994603747434, -1.0558864461933164, -1.062150220819666, -1.074677770072365, -1.1216560797699868, -1.1529749529017348, -1.1153923051436374, -1.0684139954460157, -1.090337206638239, -1.1655025021544339, -1.2030851499125312, -1.193689487973007, -1.178030051407133, -1.1561068402149095, -1.1529749529017348, -1.2124808118520556, -1.275118558115551, -1.2437996849838033, -1.1435792909622104, -1.105996643204113, -1.1529749529017348, -1.1842938260334825, -1.1310517417095112, -1.0370951223142677, -0.9807211506771217, -0.9775892633639469, -0.9525341648585487, -0.905555855160927, -0.9400066156058496, -1.0402270096274426, -1.07780965738554, -1.0183037984352192, -0.9650617141112479, -0.9462703902321992, -0.9337428409795, -0.9149515171004513, -0.8961601932214026, -0.8554456581501305, -0.7552252641285375, -0.6142903350356723, -0.3497195932582218, -0.31164079480578216, -0.3021772395598526, -0.1719374854463418, -0.06263862316748539, -0.012466927263661998, 0.04082149401698121, 0.0958187738157298, 0.08944397623278165, 0.11244167685094962, 0.08840606115922803, 0.08242318168460186, 0.11497490046712187, 0.20316800268988738, 0.20452737608926347, 0.20805168376801378, 0.18286751734231899, 0.23079121580459197, 0.34793298977011855, 0.4261519926201436, 0.5442516563791115, 0.594628281775136, 0.6474241355209887, 0.7213853759408835, 0.7301243416094846, 0.438790062538467, 0.5288908460396193, 0.5455842946160497, 0.5582459895040477, 0.72256226021316, 0.863883648208464, 1.0055244220120156, 1.0480745548825552, 1.1523902231054926, 1.1017965768603186, 1.2133955831209196, 1.3249945893815205, 1.4136173296472918, 1.4792638039182333, 1.469416832777592, 1.4398759193556683, 1.4792638039182333, 1.5744511916110988, 1.6368153421684934, 1.620403723600758, 1.5875804864652872, 1.5284986596214396, 1.466134509064045, 1.466134509064045, 1.4891107750588746, 1.4923930987724217, 1.4858284513453275, 1.4726991564911391, 1.4431582430692154, 1.4037703585066506, 1.3217122656679734, 1.233089525402202, 1.2363718491157492, 1.2626304388241258, 1.1838546696989958, 1.0394324263029242, 0.9901975705997178, 1.0558440448706596, 1.1214905191416011, 1.1050789005738657, 1.029585455162283, 0.957374333464247, 0.9508096860371529, 1.0033268654539063, 1.0098915128810004, 0.9245510963287762, 0.803105118927534, 0.7308939972294982, 0.7374586446565924, 0.7473056157972336, 0.684941465239839, 0.5864717538334265, 0.5306722507031261, 0.5044136609947494, 0.46830810014573143, 0.4453318341509019, 0.46502577643218435, 0.5175429558489377, 0.5930364012605206, 0.6980707600940274, 0.7702818817920632, 0.7669995580785162, 0.7473056157972336, 0.7801288529327044, 0.8195167374952694, 0.7965404715004398, 0.7177647023753099, 0.6324242858230856, 0.5799071064063324, 0.5634954878385969, 0.527389926989579, 0.4190732444425252, 0.26480402990581225, 0.14007572879102304, 0.08099390194717551, 0.07114693080653425, 0.054735312238798836, -0.06014601773534911, -0.26693241168881543, -0.4146369787984342, -0.42120162622552837, -0.4179193025119813, -0.5492122510538646, -0.7822572347157076, -0.9595027152472502, -1.0218668658046448, -1.0514077792265686, -1.143312843205887, -1.2549118494664877, -1.304146705169694, -1.2778881154613173, -1.231935583471658, -1.2385002308987523, -1.307429028883241, -1.3566638845864474, -1.343534589732259, -1.3238406474509765, -1.3369699423051649, -1.3599462082999945, -1.37635782686773, -1.3862047980083712, -1.379640150581277, -1.3599462082999945, -1.382922474294824, -1.4354396537115774, -1.4485689485657658, -1.3960517691490124, -1.3304052948780707, -1.2942997340290527, -1.268041144320676, -1.2549118494664877, -1.2877350866019586, -1.3107113525967882, -1.2778881154613173, -1.2614764968935819, -1.2713234680342231, -1.2516295257529406, -1.231935583471658, -1.264758820607129, -1.3107113525967882, -1.3271229711645236, -1.340252266018712, -1.3632285320135415, -1.3697931794406357, -1.3632285320135415, -1.3927694454354653, -1.4354396537115774, -1.4452866248522187, -1.4354396537115774, -1.422310358857389, -1.419028035143842, -1.422310358857389, -1.3993340928625595, -1.3533815608729003, -1.2975820577425998, -1.1990794820036081, -1.1444949581680859, -1.0521690578184875, -1.076338824303536, -1.1702268598601504, -1.205055985659045, -1.2150126193732367, -1.1636065803497961, -1.121587267616475, -1.1764049714493268, -1.2376385757757913, -1.2800677434082486, -1.2867713328475383, -1.1637897428096287, -1.139652920322504, -1.1753345891107883, -1.1586535576735395, -1.092350391452929, -1.045247111512046, -1.0237307037005412, -0.9479739990353264, -0.915561614149619, -0.9509326449950548, -0.9679432827263351, -1.0279042178969267, -1.0492063406122258, -1.0180422979408275, -0.9750858646988539, -0.9328691343787086, -0.932350362176764, -0.9282297459575327, -0.879779346596109};
        vector<double> ts2={
                -1.0342107270940626, -0.9897700094377341, -1.040306505866867, -1.0896539341209115, -1.056014310221408, -1.112429690344825, -1.1344304341623754, -0.9925782642501282, -0.9441899790636454, -0.9997384382955197, -0.9465001352395299, -0.9185340412363954, -0.8880952759808153, -0.9956288413587753, -1.0350071346823628, -1.036844613619071, -1.070389215776814, -1.1368747470880776, -1.1305926394370243, -1.1222300087794388, -1.1419063956936668, -1.0926384470553931, -1.251469323663977, -1.1749849333416664, -1.1624756839295478, -1.288570767003041, -1.1626852614420573, -1.1037555103333516, -1.1617330839365763, -0.988616362983316, -0.9639848748731401, -0.8937424622712365, -1.0050678585673771, -0.9662482652484794, -0.9094850748963159, -0.8518670078994452, -0.868384682959039, -1.0684139954460155, -1.1373155163358608, -1.0919031502948267, -1.1279198543963365, -1.198387318942769, -1.1670684458110212, -1.1827278823768952, -1.259459121549677, -1.1247879670831618, -1.1686343894676088, -1.0840734320118894, -0.9791552070205343, -0.9290450100097378, -0.9901168126166462, -1.0480567279103796, -0.9556660521717235, -0.9243471790399757, -0.8758029256857666, -0.6847577995821049, -0.5062402227311424, -0.39819011042661245, -0.19931526604001382, -0.1006608156750082, -0.07560571716960995, -0.08030354813937213, -0.01140202724952694, 0.029312507821745215, 0.04184005707444434, 0.20469819735953299, 0.40357304174613157, 0.5069253230808994, 0.4154671695681439, 0.35835025574190416, 0.4633846145754108, 0.766999558078516, 0.9409627148965116, 1.157596079990619, 1.3693059595144061, 1.4743403183479127, 1.4595698616369508, 1.6056332668897961, 1.6039921050330226, 1.4973165843427423, 1.4776226420614598, 1.4891107750588746, 1.4579286997801773, 1.362741312087312, 1.2347306872589756, 1.2232425542615608, 1.014814998451321, 1.0886672820061305, 1.0673321778680744, 0.9540920097507, 1.0066091891674533, 0.8638281076281551, 0.7341763209430453, 0.7161235405185363, 0.5585720022682763, 0.4863608805702404, 0.4551788052915431, 0.5552896785547292, 0.7341763209430453, 0.7571525869378749, 0.7998227952139869, 0.7571525869378748, 0.606165696114709, 0.545442707414088, 0.3419386371741687, 0.11053481536909927, 0.06294112152266654, -0.16353921471208227, -0.4179193025119813, -0.48356577678292295, -0.6208799749814788, -0.7866373225156067, -0.9491123463361872, -1.0410174103155057, -0.9852179071852052, -1.0820464567348442, -1.0836876185916178, -1.0984580753025797, -1.1312813124380505, -1.1197931794406357, -1.1591810640032008, -1.172310358857389, -1.0623525144535617, -1.0114764968935819, -1.0492232195993734, -1.0196823061774496, -1.0114764968935819, -0.9983472020393935, -1.0689171618806559, -1.1017403990161267, -1.1165108557270886, -1.1641045495735214, -1.190363139281898, -1.1706691970006156, -1.1608222258599743, -1.07548180930775, -0.9261360803413576, -0.8834658720652457, -0.7653022183775506, -0.5059986450073309, -0.44527565630670995, -0.2023837015042257, 0.007685016162787717, 0.14554261213176525, 0.36053481536909926, 0.45408104120519116, 0.5492684288980566, 0.6428146547341484, 0.6953318341509018, 0.8922712569637269, 0.9382237889533861, 1.053105118927534, 1.1203927550552493, 1.1794745818990968, 1.1056222983442874, 1.110545783914608, 1.1302397261958905, 1.246762218026812, 1.401031432563525, 1.4190842129880339, 1.3911844614228837, 1.404313756277072, 1.2631738365945475, 1.092493003490099, 0.9185298466721036, 0.8463187249740678, 0.6805613774399399, 0.5985032846012629, 0.6247618743096395, 0.5492684288980566, 0.5558330763251508, 0.4754161453432472, 0.3654583009394199, 0.41797548035617327, 0.3572524916555522, 0.3851522432207024, 0.3539701679420051, 0.3884345669342495, 0.5000335731948503, 0.49346892576775614, 0.3277115782336284, 0.3195057689497607, 0.2866825318142899, 0.15374842141563297, 0.12913099356402985, -0.06944959110556875, -0.23192461492614946, -0.4157347428847862, -0.5995448708434229, -0.8293075307917188
        };
        ts=ts2;
        TREE_HEAD::clear_all();
        auto arra=ARRA::get_arrangement_DP_no_permautation(ts,4);
        TREE_HEAD::ts_length=ts.size();


        auto arras =ARRA::get_several_segment(TREE_HEAD::ts_length, 4);
        auto arra2=arras.at(0);

        vector<vector<double>>tss = vector<vector<double>>();
        tss.emplace_back(ts);
        auto lll2=ARRA::l_batch_swap_imp__(tss, arra2, 4,20,1.001);


        for (int k=0;k<lll2.size();k++){
            for (int i=0;i<ts.size();i++){
                if (lll2.at(k).at(i)){
                    cout<<ts.at(i)<<", ";
                }

            }
            cout<<endl<<endl;
        }





        cout<<"For build and query mode type: "<<endl;
        cout<<"java -jar dstree-1.0-SNAPSHOT.jar [dataset] [current_node_size] [index file] [queryset] [threshold]"<<endl;
        cout<<"For build only mode type: "<<endl;
        cout<<"java -jar dstree-1.0-SNAPSHOT.jar [dataset] [current_node_size] [index file]"<<endl;
        cout<<"For query only mode type: "<<endl;
        cout<<"java -jar dstree-1.0-SNAPSHOT.jar [index file] [queryset]"<<endl;
    }
    clear_memory();
    return 0;
}
