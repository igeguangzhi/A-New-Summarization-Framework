
#include "globals.h"
#ifndef MAIN_CPP_SAXUTIL_H
#define MAIN_CPP_SAXUTIL_H


class SAX{
public:

    static int compare(const void *a, const void *b)
    {
        float * c = (float *) b - 1;
        if (*(float*)a>*(float*)c && *(float*)a<=*(float*)b) {
            //printf("Found %lf between %lf and %lf\n",*(float*)a,*(float*)c,*(float*)b);
            return 0;
        }
        else if (*(float*)a<=*(float*)c) {
            return -1;
        }
        else
        {
            return 1;
        }
    }


    static vector<sax_type> sax_from_paa(vector<double>& paa,int segments){
        auto ret=vector<sax_type>(segments);
        sax_from_paa(&paa[0],&ret[0],segments);
        return  ret;
    }

    static  void sax_from_paa (double *paa, sax_type *sax, int segments) {
        int cardinality=256;
        int offset = ((cardinality - 1) * (cardinality - 2)) / 2; //起始位置
        //printf("FROM %lf TO %lf\n", sax_breakpoints[offset], sax_breakpoints[offset + cardinality - 2]);



        int si;
        for (si=0; si<segments; si++) {
            sax[si] = 0;


            float value=paa[si];

            float *res = (float *) bsearch(&value, &sax_breakpoints[offset], cardinality - 1,
                                           sizeof(float ), compare);

            if(res != NULL)
            {
                //sax[si] = (int) (res -  &sax_breakpoints[offset]);
                sax[si] = (sax_type) (res -  &sax_breakpoints[offset]);
            }
            else if (paa[si] > 0)
            {
                sax[si] = cardinality-1;
            }
        }
        return;
    }



    static double minidist2_double_to_isax(double value, sax_type sax)
    {

        double distance = 0;
        const int max_cardinality=256;
        int offset = ((max_cardinality - 1) * (max_cardinality - 2)) / 2;

        sax_type region_lower = sax;
        sax_type region_upper = sax;

        double breakpoint_lower = 0; // <-- TODO: calculate breakpoints.
        double breakpoint_upper = 0; // <-- - || -

        if (region_lower == 0) {
            breakpoint_lower = DOUBLE_Min_VALUE;
        }
        else
        {
            breakpoint_lower = sax_breakpoints[offset + region_lower - 1];
        }
        if (region_upper == max_cardinality - 1) {
            breakpoint_upper = DOUBLE_MAX_VALUE;
        }
        else
        {
            breakpoint_upper = sax_breakpoints[offset + region_upper];
        }


        if (breakpoint_lower > value) {
            distance += pow(breakpoint_lower - value, 2);
        }
        else if(breakpoint_upper <value) {
            distance += pow(breakpoint_upper - value, 2);
        }

        return distance;
    }

    //使用上界和下界的平均值来估计
    static void approximate_value_from_SAX(vector<sax_type >&sax, vector<double>& data){
        int size=sax.size();
        data.resize(size);
        for (int i=0;i<size;i++){
            data.at(i)=sax_to_double(sax.at(i));
        }
    }

    static void approximate_value_from_SAX_mybase(vector<sax_type >&sax, vector<double>& data){
        int size=sax.size();
        if (data.size()!=sax.size()){
            cout<<"wrong length"<<endl;
            exit(4);
        }

        for (int i=0;i<size;i++){
            data.at(i)=(sax[i]-128)*0.1;
        }
    }


    static vector<sax_type> mysax_from_paa(vector<double>& paa,int segments){
        auto ret=vector<sax_type>(segments);
        for(int i=0;i<segments;i++){
            int dd= round(paa.at(i)*10)+128;
            if (dd<0) dd=0;
            else if (dd>=256)  dd=255;
            ret.at(i)=(unsigned char)dd;
        }
        return  ret;
    }





    //单个sax转为double
    static double sax_to_double( sax_type sax)
    {

        const int max_cardinality=256;
        int offset = ((max_cardinality - 1) * (max_cardinality - 2)) / 2;

        sax_type region_lower = sax;
        sax_type region_upper = sax;

        double breakpoint_lower = 0; // <-- TODO: calculate breakpoints.
        double breakpoint_upper = 0; // <-- - || -

        if (region_lower == 0) {
            breakpoint_lower = DOUBLE_Min_VALUE;
        }
        else
        {
            breakpoint_lower = sax_breakpoints[offset + region_lower - 1];
        }
        if (region_upper == max_cardinality - 1) {
            breakpoint_upper = DOUBLE_MAX_VALUE;
        }
        else
        {
            breakpoint_upper = sax_breakpoints[offset + region_upper];
        }

        if (region_lower == 0){
            return breakpoint_upper-0.24251; //按照最后一个位置的偏差计算的……，仅用于均值估计
        }
        if (region_upper == max_cardinality - 1) {
            return breakpoint_lower+0.24251;
        }

        return (breakpoint_lower+breakpoint_upper)/2;
    }



};

#endif //MAIN_CPP_SAXUTIL_H
