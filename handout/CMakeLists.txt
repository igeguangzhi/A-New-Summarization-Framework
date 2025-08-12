cmake_minimum_required(VERSION 3.15)
project(DSTreeCPP)

#include 文件目录 前置
include_directories(D:/boost_1_68_0/include/boost-1_68/)
include_directories(D:/OpenCV-MinGW-Build-OpenCV-4.1.0-x64/include)
include_directories(C:/Users/admin/Downloads/eigen-3.3.9)
include_directories(./DynamicSplit)
include_directories(./Util)
include_directories(./PAM)
include_directories(./)

#-L link library path 前置
LINK_DIRECTORIES(D:/boost_1_68_0/lib) #仅适用于调用后创建的目标


# 必须后置
add_executable(dst main.cpp)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O2  -std=c++11")


#ld -l --verbose
#target_link_options(dst PRIVATE "LINKER:--verbose") #瞎TM寻找lib的 名称，我也是服了，只能verbose 调试


#静态链接写法 
set(CMAKE_EXE_LINKER_FLAGS " -static")
target_link_libraries(dst -lboost_serialization-mgw81-mt-x64-1_68)

#动态链接写法 During startup program exited with code 0xc0000135. 本质原因是运行时库没有装好，需要运行时加入lib
#target_link_libraries(dst -llibboost_serialization-mgw81-mt-x64-1_68)
