#pragma once
#include "OsterLib/geometry/definitions.h"
#include "OsterLib/geometry/get.h"

namespace geometry{
    template<uint64_t DIMENSIONS,typename DOMAIN,typename VALUE_T>
    void print(const BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>& point, std::string_view desc = "", bool newline = false)
    {
        if (!desc.empty())
            std::cout << desc.data() << ": ";
        std::cout << "(";

        [&]<std::uint64_t... Is>(std::index_sequence<Is...>) {
            ((
                std::cout
                    << (Is == 0 ? "" : ",")
                    << exec<Get,Is>(point)
            ), ...);
        }(std::make_index_sequence<DIMENSIONS>());

        std::cout << ")";
        if (newline)
            std::cout << std::endl;
    }

    template<uint64_t DIMENSIONS,typename DOMAIN,typename VALUE_T>
    void print(const BasicPolyline<DIMENSIONS,DOMAIN,VALUE_T>& pl){
        std::cout<<'[';
        for(uint64_t first=0,second=1;first<pl.number_segments();++first,++second){
            std::cout<<"(";print(pl.vertices().at(first));std::cout<<",";print(pl.vertices().at(second));std::cout<<")";
            if(second<pl.number_segments())
                std::cout<<",";
        }
        std::cout<<"]"<<std::endl;
    }

    template<uint64_t DIMENSIONS,typename DOMAIN,typename VALUE_T>
    void print(const std::vector<BasicPolyline<DIMENSIONS,DOMAIN,VALUE_T>>& pls){
        for(const BasicPolyline<DIMENSIONS,DOMAIN,VALUE_T>& pl:pls)
            print(pl);
    }

    template<typename VALUE_T>
    void print(const BasicPolygon<2,Euclid,VALUE_T>& pg){
        std::cout<<"outer: ";
        if(!pg.vertices().empty()){
            for(auto& vertice:pg.vertices())
                print(vertice);
        }
        else std::cout<<"NaN";
        std::cout<<std::endl;
    }

    template<uint64_t DIMENSIONS,typename DOMAIN>
    void print(const Intersection<DOMAIN,DIMENSIONS>& is){
        std::cout<<"intersection: point";print(is.point());
        std::cout<<"first ID: "<<is.first_elem_id()<<"; "<<"second ID: "<<is.second_elem_id()<<std::endl;
    }

    template<uint64_t DIMENSIONS,typename DOMAIN>
    void print(const std::vector<Intersection<DOMAIN,DIMENSIONS>>& iss){
        for(const Intersection<DOMAIN,DIMENSIONS>& is:iss)
            print(is);
    }
}