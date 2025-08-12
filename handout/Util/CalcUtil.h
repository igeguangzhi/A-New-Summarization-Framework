//
// Created by admin on 2024/9/15.
//

#include "../globals.h"

#ifndef MAIN_CPP_CALCUTIL_H
#define MAIN_CPP_CALCUTIL_H


class CalcUtil {
public:
    template <class T>
    static void calculate_mu_std(T * S,  int start_pos,  int end_pos,T * mu, T * sigma){ //包括前面但是不包括后面
        T ex = 0.0;   T ex2 = 0.0;
        int w=end_pos-start_pos;
        for (int i = start_pos; i <end_pos; i++) {
            ex += S[i];
            ex2 += S[i] * S[i];
        }
        *mu= ex / w;
        *sigma = ex2 / w;
        *sigma=*sigma - *mu * *mu;
        //如果方差算出来小于0，只可能是因为数据误差所致
        if (*sigma>0){
            *sigma = sqrt(*sigma);
        } else{
            *sigma=0;
        }
        return;
    }


    template <class T>
    static double calculate_mu(T * S, unsigned long long start_pos, unsigned long long end_pos){ //包括前面但是不包括后面
        T ex = 0L;
        int w=end_pos-start_pos;
        for (int i = start_pos  ; i <end_pos; i++) {
            ex += S[i];
        }
        //如果方差算出来小于0，只可能是因为数据误差所致
        return ex / w;
    }

    static double avg(vector<double>& timeSeries) {
            return avg(timeSeries, 0, timeSeries.size());
        }



    static double avg(vector<double>& timeSeries, int start, int end) {
            //return mean.evaluate(timeSeries,start,(end - start));
            return calculate_mu<double>(&timeSeries[0], start, end);

        }


    static double deviation(vector<double>& timeSeries, int start, int end) {
            double mean, std;
            calculate_mu_std<double>(&timeSeries[0], start, end,&mean, &std);
            return std;
            //return sqrt(variance.evaluate(timeSeries, start, (end - start)));
        }

    static double deviation(vector<double>& timeSeries) {
            return deviation(timeSeries, 0, timeSeries.size());
        }

    static vector<double> z_Normalize(vector<double> timeSeries) {
        vector<double> ret =  vector<double>(timeSeries.size());
            double mean = avg(timeSeries);
            double std = deviation(timeSeries);
            if (std == 0)
                std = 1;
            for (int i = 0; i < ret.size(); i++) {
                ret[i] = (timeSeries[i] - mean) / std;
            }
            return ret;
        }

    static void  avgBySegments(vector<double>& timeSeries, vector<short>& segments,  vector<double>& ret) {
        int size=segments.size();
        ret.resize(size);
            int start = 0,end;
            for (int i = 0; i < size; i++) {
                end = segments[i];
                ret[i] = avg(timeSeries, start, end);
                start = end;
            }

        }

    static void devBySegments(vector<double>& timeSeries, vector<short>& segments, vector<double>& ret) {
        int size=segments.size();
        ret.resize(size);
            int start = 0,end;
            for (int i = 0; i < size; i++) {
                end = segments[i];
                ret[i] = deviation(timeSeries, start, end);
                start = end;
            }
        }


    static void dev_avgBySegments(vector<double>& timeSeries, vector<short>& segments, vector<double>& mean,vector<double>& std) {
        int size=segments.size();
        mean.resize(size);
        std.resize(size);
        int start = 0,end;
        for (int i = 0; i < size; i++) {
            end = segments[i];
            //double mean_tmp, stdtmp;
            calculate_mu_std<double>(&timeSeries[0], start, end,&mean[i], &std[i]);

            //ret[i] = deviation(timeSeries, start, end);
            start = end;
        }
    }



    //采取划分方式选择一个segment 进行分割
    static vector<short> v_split_plan(vector<short> &points, short minLength) {
            vector<short> newPoints = vector<short>(points.size() * 2);
            int c = 0;
            for (int i = 0; i < points.size(); i++) {
                short length = points[i]; //i==0
                if (i > 0)
                    length = (short) (points[i] - points[i - 1]);

                if (length >= minLength * 2) {//可以进行分割
                    int start = 0;
                    if (i > 0)
                        start = points[i - 1];
                    newPoints[c++] = (short) (start + length / 2);
                }
                newPoints[c++] = points[i];
            }

            vector<short> ret = vector<short>(c);//vector<short> ret = new short[c];
            //System.arraycopy(newPoints, 0, ret, 0, ret.current_node_size());
            // source_Position到source_Position + length - 1的组件从destination_Position复制到目标数组到destination_Position + length - 1
            //public static void arraycopy(Object source_arr, int sourcePos, Object dest_arr, int destPos, int len)
            //System.arraycopy(newPoints, 0, ret, 0, ret.current_node_size());
            // copy (InputIterator first, InputIterator last, OutputIterator result);
            // range [first,last) into the range beginning at result.
            std::copy(&newPoints[0], &newPoints[0]+ret.size(), &ret[0]); //TODO check
            return ret;
        }
};




#endif //MAIN_CPP_CALCUTIL_H
