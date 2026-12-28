#pragma once
#include <cstdint>
#include <vector>
#include "OsterLib/geometry/Line.h"
#include <future>
#include <algorithm>
#include <numeric>
#include <unordered_set>
#include <iostream>
#include "OsterLib/geometry/algorithms.h"
#include <span>
#include <ranges>
#include <functional>
#include <thread>
#include "OsterLib/geometry/Intersection.h"
#include "OsterLib/geometry/BasicGeometry.h"
#include "OsterLib/geometry/Point.h"
#include "OsterLib/geometry/length.h"
#include "OsterLib/geometry/planar.h"
#include "OsterLib/geometry/coplanar.h"

namespace geometry{

template<uint64_t DIMENSIONS,typename DOMAIN,typename VALUE_T= long double>
class BasicPolyline:public BasicGeometry<false,DIMENSIONS,Euclid>{
    std::vector<BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>> vertices_;
    mutable double length_ = 0.;
    mutable bool length_defined_=false;
public:
    BasicPolyline() = default;
    explicit BasicPolyline(std::initializer_list<BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>> il):
        vertices_(il.begin(),il.end()){}

    template<template<typename P, typename...> typename RANGE, typename P,
         std::enable_if_t<!std::is_same_v<RANGE<P>, std::initializer_list<P>>, int> = 0>
    BasicPolyline(RANGE<P>&& range){
        if(reinterpret_cast<void*>(&range)!=reinterpret_cast<void*>(&vertices_)){
            if constexpr(std::is_same_v<P,BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>>){
                vertices_ = std::move(std::vector<BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>>(
                        std::make_move_iterator(range.begin()),
                        std::make_move_iterator(range.end())));
            }
            else{
                vertices_ = [](auto r){
                    std::vector<BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>> result;
                    for(auto p:r)
                        result.emplace_back(p);
                    return result;
                }(std::move(range));
            }
        }
    }

    template<template<typename P, typename...> typename RANGE, typename P,
         std::enable_if_t<!std::is_same_v<RANGE<P>, std::initializer_list<P>>, int> = 0>
    BasicPolyline(const RANGE<P>& range){
        if(reinterpret_cast<const void*>(&range)!=reinterpret_cast<void*>(&vertices_)){
            if constexpr(std::is_same_v<P,BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>>){
                vertices_ = std::move(std::vector<BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>>(
                        range.begin(),
                        range.end()));
            }
            else{
                vertices_ = [](const auto& r){
                    std::vector<BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>> result;
                    for(auto p:r)
                        result.emplace_back(p);
                    return result;
                }(range);
            }
        }
    }

    BasicPolyline(const BasicPolyline& other):
        vertices_(other.vertices_),
        length_(other.length_),
        length_defined_(other.length_defined_){}
    BasicPolyline(BasicPolyline&& other):
        vertices_(std::move(other.vertices_)),
        length_(other.length_),
        length_defined_(other.length_defined_){}

    BasicPolyline& operator=(const BasicPolyline& other)
    {
        if(this!=&other){
            vertices_ = other.vertices_;
            length_ = other.length_;
            length_defined_ = other.length_defined_;
        }
        return *this;
    }
    BasicPolyline& operator=(BasicPolyline&& other)
    {
        if(this!=&other){
            vertices_ = std::move(other.vertices_);
            length_ = other.length_;
            length_defined_ = other.length_defined_;
        }
        return *this;
    }
    public:
    double length(/*mode (cartesian/geographic)*/) const noexcept{
        if(length_defined_)
            return length_;
        else{
            length_ = exec<Length,2>(*this);
            length_defined_ = true;
            return length_;
        }
    }
    template<typename G>
    std::vector<BasicPolyline> cut(const G& other,bool left_forward) const{
        return exec<Cut,2>(*this,other,left_forward);
    }
    void append(std::array<VALUE_T,DIMENSIONS> coord) noexcept{
        append<decltype(coord)>(std::move(coord));
    }

    template<typename P>
    void append(P coord) noexcept{
        static_assert(dimensions<P>()>0);
        if(!vertices_.empty()){
            if constexpr (std::is_same_v<P,BasicPoint<dimensions<P>(),DOMAIN>>){
                if(vertices_.back()!=coord &&
                    vertices_.front()!=coord)
                    length_defined_ = false;
            }
            else{
                BasicPoint<DIMENSIONS,DOMAIN,VALUE_T> bpoint(coord);
                if(vertices_.back()!=bpoint)
                    length_defined_ = false;
                vertices_.emplace_back(std::move(bpoint));
                return;
            }
        }
        else length_defined_ = false;
        vertices_.emplace_back(std::move(coord));
    }

    template<typename OTHER_VALUE_T>
    void insert(uint64_t coord_id,Point<DOMAIN,DIMENSIONS,OTHER_VALUE_T> coord) noexcept{
        if(coord_id>=vertices_.size())
            append(coord);
        else{
            if(vertices_[coord_id]!=coord || (coord_id>0 && vertices_[coord_id-1]!=coord))
                length_defined_ = false;
            vertices_.emplace(vertices_.begin()+coord_id,std::move(coord));
        }
    }
    void erase(uint32_t coord_id) noexcept{
        if(vertices_.empty())
            return;
        uint64_t erased_id = coord_id>=vertices_.size()?vertices_.size()-1:coord_id;
        Point<DOMAIN,DIMENSIONS> coord = vertices_[erased_id];
        vertices_.erase(vertices_.begin()+erased_id);
        length_defined_ = false;
    }
    properties::Planarity<DIMENSIONS,DOMAIN> is_planar() const{
        return exec<Planar,DIMENSIONS>(*this);
    }
    size_t number_vertices() const noexcept{
        return vertices_.size();
    }
    size_t number_segments() const noexcept{
        return vertices_.size()<2?0:vertices_.size()-1;
    }
    const std::vector<Point<Euclid,DIMENSIONS>>& vertices() const noexcept{
        return vertices_;
    }
    
};

template<uint64_t DIMENSIONS,typename DOMAIN,typename VALUE_T = long double>
using Polyline = BasicPolyline<DIMENSIONS,DOMAIN,VALUE_T>;


}
#include "equivalent.h"
#include "cut.h"
#include "clip.h"
#include "intersects.h"

namespace geometry{
    template<typename VALUE1_T, typename VALUE2_T,typename DOMAIN>
    std::vector<BasicPolyline<2,DOMAIN,std::common_type_t<
            std::common_type_t<VALUE1_T,VALUE2_T>,long double>>> clip
    (   const BasicPolyline<2,DOMAIN,VALUE1_T>& cutted,
        const BasicLine<2,DOMAIN,VALUE2_T>& cutting,
        bool left_forward)
    {
        using value_result_t = std::common_type_t<VALUE1_T,VALUE2_T>;
        using max_prec_t = std::common_type_t<value_result_t,long double>;
        std::vector<BasicPolyline<2,DOMAIN,max_prec_t>> result;
        std::vector<Intersection<DOMAIN,2>> turns = exec<Intersections,2>(cutted,cutting);
        bool in = false;
        auto& vertices = cutted.vertices();
        using vertices_t = std::decay_t<decltype(vertices)>;
        uint64_t number_segments = cutted.number_segments();
        auto intersection_openning = [left_forward,&vertices,&cutting](const Intersection<DOMAIN,2>& is){
            const Point<DOMAIN,2,max_prec_t>& first_1 = vertices.at(is.first_elem_id());
            const Point<DOMAIN,2,max_prec_t>& second_1 = vertices.at(is.first_elem_id()+1);
            const Point<DOMAIN,2,max_prec_t>& first_2 = cutting.first();
            const Point<DOMAIN,2,max_prec_t>& second_2 = cutting.second();
            long double side = cross(first_2, second_2, first_1);
            if(side>0)
                return !left_forward;
            else return left_forward; 
        };
        if(!turns.empty())
            in = !intersection_openning(turns.front());
        else return result;
        print(turns);
        for(uint64_t i=0;i<turns.size();i+=2){
            if(in){
                if(result.empty())
                    result.emplace_back();
                typename vertices_t::const_iterator begin = 
                        (i==0?
                        vertices.begin():
                        vertices.begin()+
                            turns[i].first_elem_id()+1);
                typename vertices_t::const_iterator end = 
                        (i==turns.size()-1?
                        vertices.begin()+
                            turns[i].first_elem_id()+1:
                        vertices.begin()+
                            turns[i+1].first_elem_id());
                auto& last = result.back();
                for(const typename vertices_t::value_type& vertice:
                        std::span(begin,end))
                    last.append(vertice);
                if(i<turns.size()-1)
                    last.append(turns[i+1].point());
                else last.append(turns[i].point());
                in = false;
            }
            else {
                in = true;
                auto& last = result.emplace_back();
                last.append(turns[i].point());
                if(i==turns.size()-1){
                    typename vertices_t::const_iterator begin = 
                        vertices.begin()+
                            turns[i].first_elem_id()+1;
                    typename vertices_t::const_iterator end = 
                            vertices.end();
                    for(const typename vertices_t::value_type& vertice:
                            std::span(begin,end))
                        if(vertice!=last.vertices().back())
                            last.append(vertice);
                }
            }
        }
        return result;
    }

    template<typename VALUE1_T, typename VALUE2_T,typename DOMAIN>
    std::vector<BasicPolyline<2,DOMAIN,std::common_type_t<
            std::common_type_t<VALUE1_T,VALUE2_T>,long double>>> cut
    (   const BasicPolyline<2,DOMAIN,VALUE1_T>& cutted,
        const BasicPolyline<2,DOMAIN,VALUE2_T>& cutting,
        bool left_forward)
    {
        using value_result_t = std::common_type_t<VALUE1_T,VALUE2_T>;
        using max_prec_t = std::common_type_t<value_result_t,long double>;
        std::vector<BasicPolyline<2,DOMAIN,max_prec_t>> result;
        std::vector<Intersection<DOMAIN,2>> turns = exec<Intersections,2>(cutted,cutting);
        bool in = false;

        auto intersection_openning = [left_forward,&cutted,&cutting](const Intersection<DOMAIN,2>& is){
            const Point<DOMAIN,2,max_prec_t>& first_1 = cutted.vertices().at(is.first_elem_id());
            const Point<DOMAIN,2,max_prec_t>& second_1 = cutted.vertices().at(is.first_elem_id()+1);
            const Point<DOMAIN,2,max_prec_t>& first_2 = cutting.vertices().at(is.second_elem_id());
            const Point<DOMAIN,2,max_prec_t>& second_2 = cutting.vertices().at(is.second_elem_id()+1);
            long double side = cross(first_2, second_2, first_1);
            if(side>0)
                return !left_forward;
            else return left_forward; 
        };
        if(!turns.empty())
            in = !intersection_openning(turns.front());
        else return result;
        std::sort(turns.begin(),turns.end(),
        [&cutted](const Intersection<DOMAIN,2>& lhs,const Intersection<DOMAIN,2>& rhs){
            if(lhs.first_elem_id()==rhs.first_elem_id()){
                const Point<DOMAIN,2>& begin_lhs = cutted.vertices().at(lhs.first_elem_id());
                const Point<DOMAIN,2>& begin_rhs = cutted.vertices().at(rhs.first_elem_id());
                if(pythagoras2(begin_lhs,lhs.point())==pythagoras2(begin_rhs,rhs.point()))
                    return lhs.second_elem_id()<rhs.second_elem_id();
                else return pythagoras2(begin_lhs,lhs.point())<pythagoras2(begin_rhs,rhs.point());
            }
            else return lhs.first_elem_id()<rhs.first_elem_id();
        });
        print(turns);
        for(uint64_t i=0;i<turns.size();++i){
            BasicPolyline<2,DOMAIN,max_prec_t>* current;
            if(in){
                current = result.empty()?&result.emplace_back():&result.back();
                while(i+1<turns.size() && intersection_openning(turns[i+1])){
                    ++i;
                }
                if(i>=turns.size())
                    break;
                uint64_t start_vertice = (i==0)?0:turns[i-1].first_elem_id()+1;
                uint64_t last_vertice = 0;
                last_vertice = turns[i].first_elem_id()+1;
                                        
                for(uint64_t j=start_vertice;j<last_vertice;++j){
                    print(cutted.vertices().at(j),"added vertice",true);
                    current->append(cutted.vertices().at(j));
                }
                print(turns[i].point(),"added vertice",true);
                current->append(turns[i].point());
                in=false;
                std::cout<<"Made polyline"<<std::endl;
                print(result.back());
            }
            else {
                while(i+1<turns.size() && intersection_openning(turns[i+1])){
                    ++i;
                }
                if(i>=turns.size())
                    break;
                if(!result.empty() && result.back().vertices().back()==turns[i].point()){
                    current = &result.back();
                }
                else{
                    current = &result.emplace_back();
                    print(turns[i].point(),"added vertice",true);
                    current->append(turns[i].point());
                }
                in=true;
            }

        }
        return result;
    }

    template<typename VALUE1_T, typename VALUE2_T,typename DOMAIN>
    bool equivalent(const BasicPolyline<2,DOMAIN,VALUE1_T>& first,
            const BasicPolyline<2,DOMAIN,VALUE2_T>& second) noexcept
    {
        using value_result_t = std::common_type_t<VALUE1_T,VALUE2_T>;
        using max_prec_t = std::common_type_t<value_result_t,long double>;
        typename std::vector<BasicPoint<2,DOMAIN,max_prec_t>>::const_iterator iter = 
            std::find(second.vertices().begin(),second.vertices().end(),
            first.vertices().front());
        if(iter==second.vertices().end())
            return false;
        else{
            uint64_t last = first.number_segments();
            uint64_t j_count = 0;
            for(uint64_t i = 0, j = std::distance(second.vertices().begin(),iter);
                i<=last && j_count<=second.number_segments();
                ++i,j=(j+1)%second.number_vertices(),++j_count)
            {
                for(uint64_t j_loc=(j+1)%second.number_vertices(),j_tmp = j;
                    j_loc!=j_tmp && second.vertices().at(j)==second.vertices().at(j_loc);
                    j=(j+1)%second.number_vertices(),
                    j_loc = (j+1)%second.number_vertices()){++j_count;}
                for(uint64_t i_loc=(i+1)%first.number_vertices(),i_tmp = j;
                    i_loc!=i_tmp && first.vertices().at(i)==first.vertices().at(i_loc);
                    i=(i+1)%first.number_vertices(),
                    i_loc = (i+1)%first.number_vertices()){}
                if(i<=last && first.vertices().at(i)!=second.vertices().at(j))
                    return false;
                continue;
            }
            for(;j_count<=second.number_segments();++j_count)
                if(second.vertices().at(j_count%second.number_segments())!=
                    second.vertices().at((j_count+1)%second.number_segments()))
                    return false;
            return true;
        }
    }
}

#include "cut.h"
#include "intersections.h"
#include "intersects.h"

namespace geometry{
    template<std::size_t PL_DIMENSIONS,std::size_t LINE_DIMENSIONS,
        typename VALUE1_T, typename VALUE2_T,typename DOMAIN>
    std::vector<Intersection<DOMAIN,
        osterlib::Max<PL_DIMENSIONS,LINE_DIMENSIONS>::value>> intersections(
        const BasicPolyline<PL_DIMENSIONS,DOMAIN,VALUE1_T>& pl,
        const BasicLine<LINE_DIMENSIONS,DOMAIN,VALUE2_T>& line)
    {
        using value_result_t = std::common_type_t<VALUE1_T,VALUE2_T>;
        using max_prec_t = std::common_type_t<value_result_t,long double>;
        constexpr std::size_t intersections_dim = 
            osterlib::Max<PL_DIMENSIONS,LINE_DIMENSIONS>::value;
        std::vector<Intersection<DOMAIN,intersections_dim>> result;
        if(line.first()==line.second() || pl.number_segments()==0)
            return {};
        
        for(uint64_t i = 0;i<pl.number_segments();++i){
            BasicLine<intersections_dim,DOMAIN,max_prec_t> current_line(
                pl.vertices().at(i),
                pl.vertices().at(i+1));
            auto found = exec<Intersections,
                    intersections_dim>(current_line,line);
            if(!found.empty()){
                Point<DOMAIN,intersections_dim> point({found.front().point().template get<0>(),
                        found.front().point().template get<1>()});
                if(!result.empty()){
                    if(result.back().point()!=point){
                        result.push_back(Intersection(point,i,0,current_line,line));
                    }
                    else continue;
                }
                else{
                    result.push_back(Intersection(point,i,0,current_line,line));
                }
            }
            else continue;
        }
        std::sort(result.begin(),result.end(),
            [](const Intersection<DOMAIN,intersections_dim>& lhs,
                const Intersection<DOMAIN,intersections_dim>& rhs)
        {
            if(lhs.second_elem_id() != rhs.second_elem_id())
                return lhs.second_elem_id() < rhs.second_elem_id();
            if(lhs.second_ratio() != rhs.second_ratio())
                return lhs.second_ratio() < rhs.second_ratio();
            return lhs.first_elem_id() < rhs.first_elem_id();
        });
        return result;
    }

    template<uint64_t DIM1, uint64_t DIM2,typename VALUE1_T, typename VALUE2_T,typename DOMAIN>
    std::vector<Intersection<DOMAIN,osterlib::Max<DIM1,DIM2>::value>> intersections(
        const BasicPolyline<DIM1,DOMAIN,VALUE1_T>& pl1,
        const BasicPolyline<DIM2,DOMAIN,VALUE2_T>& pl2)
    {
        using value_result_t = std::common_type_t<VALUE1_T,VALUE2_T>;
        constexpr uint64_t dim_result = osterlib::Max<DIM1,DIM2>::value;
        using max_prec_t = std::common_type_t<value_result_t,long double>;
        std::vector<Intersection<DOMAIN,dim_result>> result;
        if(pl2.vertices().empty() || pl1.vertices().empty())
            return {};
        for(uint64_t i = 0;i<pl1.number_segments();++i){
            BasicLine<DIM1,DOMAIN,max_prec_t> l1(
                        pl1.vertices().at(i),
                        pl1.vertices().at(i+1));
            for(uint64_t j = 0;j<pl2.number_segments();++j){
                BasicLine<DIM2,DOMAIN,max_prec_t> l2(
                        pl2.vertices().at(j),
                        pl2.vertices().at(j+1));
                if(auto found = exec<Intersections,dim_result>(l1,l2);
                    !found.empty()){
                    BasicPoint<dim_result,DOMAIN,max_prec_t> point(found.front().point());
                    if(!result.empty()){
                        //may contain a lot of intersections in different geometries
                        if(result.back().point()!=point && result.front().point()!=point)
                            result.push_back(Intersection<DOMAIN,dim_result>(point,i,j));
                        else continue;
                    }
                    else result.push_back(Intersection<DOMAIN,dim_result>(point,i,j));
                }
                else continue;
            }
        }
        std::sort(result.begin(),result.end(),
            [](const Intersection<DOMAIN,dim_result>& lhs,
                    const Intersection<DOMAIN,dim_result>& rhs)
        {
            if(lhs.second_elem_id() != rhs.second_elem_id())
                return lhs.second_elem_id() < rhs.second_elem_id();
            if(lhs.second_ratio() != rhs.second_ratio())
                return lhs.second_ratio() < rhs.second_ratio();
            return lhs.first_elem_id() < rhs.first_elem_id();
        });
        return result;
    }

    template<uint64_t DIMENSIONS,typename DOMAIN,typename VALUE_T>
    double length(const BasicPolyline<DIMENSIONS,DOMAIN,VALUE_T>& pl) noexcept{
        long double result = 0;
        uint64_t number_segments = pl.number_segments();
        for(uint64_t i = 0;i<number_segments;++i)
            result+=exec<Distance,DIMENSIONS>(
                    pl.vertices().at(i+1),pl.vertices().at(i));
        return result;
    }

}


#include "OsterLib/linalgebra/Strategy.h"

namespace geometry{
    template<uint64_t DIM,typename DOMAIN,typename VALUE_T>
    properties::Planarity<DIM,DOMAIN> planar(const BasicPolyline<DIM,DOMAIN,VALUE_T>& pl){
        using return_t = properties::Planarity<DIM,DOMAIN>;
        using calc_t = std::conditional_t<std::is_floating_point_v<VALUE_T>,
                VALUE_T, long double>;
        if(pl.number_vertices()<3)
            return return_t::degenerate();
        if constexpr(DIM==2){
            calc_t wise_value = 0;
            calc_t max_x = 0,max_y = 0;
            calc_t x0 = (calc_t)exec<Get,0>(pl.vertices()[0]);
            calc_t y0 = (calc_t)exec<Get,1>(pl.vertices()[0]);
            for(uint64_t i=0;i<pl.number_vertices();++i){
                calc_t dx = (calc_t)exec<Get,0>(pl.vertices()[i]) - x0;
                calc_t dy = (calc_t)exec<Get,1>(pl.vertices()[i]) - y0;
                max_x = std::max(max_x,std::abs(dx));
                max_y = std::max(max_y,std::abs(dy));
                calc_t dxn = (calc_t)exec<Get,0>(pl.vertices()[(i+1)%pl.number_vertices()]) - x0;
                calc_t dyn = (calc_t)exec<Get,1>(pl.vertices()[(i+1)%pl.number_vertices()]) - y0;
                wise_value+=dx*dyn-dxn*dy;
            }
            return return_t::from_wise(wise_value,std::max(max_x,calc_t(1))*
                        std::max(max_y,calc_t(1))*(calc_t)pl.number_vertices()*
                        std::numeric_limits<calc_t>::epsilon());
        }
        else {
            //@todo
            //reinterpret get<1> as linalgebra[1] by view
            linalgebra::Vector<DIM,true,VALUE_T> e1{};
            linalgebra::Vector<DIM,true,VALUE_T> e2{};
            linalgebra::Vector<DIM,true,VALUE_T> p0 = 
                linalgebra::as_vector(pl.vertices()[0].data());
            {
                uint64_t p1_id = 1;
                for(;p1_id<pl.number_vertices();++p1_id){
                    if(pl.vertices()[0]!=
                        pl.vertices()[p1_id])
                        break;
                    else continue;
                }
                if(p1_id==pl.number_vertices())
                    return return_t::degenerate();
                e1 = linalgebra::Sub()(
                    linalgebra::as_vector(pl.vertices()[p1_id].data()),
                    p0);
                BasicStraight<DIM,DOMAIN,VALUE_T> straight;
                straight.basis(e1);
                straight.origin(p0);
                bool found = false;
                uint64_t i = p1_id+1;
                for(;i<pl.number_vertices();++i){
                    if(!point_on_straight(straight,pl.vertices()[i])){
                        found = true;
                        break;
                    }
                    else continue;
                }
                if(!found)
                    return return_t::degenerate();
                else e2 = linalgebra::Sub()(
                    linalgebra::as_vector(pl.vertices()[i].data()),
                    p0);
            }
            auto gram11 = (calc_t)linalgebra::InnerProduct()(e1, e1);
            auto gram12 = (calc_t)linalgebra::InnerProduct()(e1, e2);
            auto gram22 = (calc_t)linalgebra::InnerProduct()(e2, e2);
            calc_t max_gram = std::max({gram11,std::abs(gram12),gram22});
            calc_t det_gram = gram11 * gram22 - gram12 * gram12;
            calc_t wise_value = 0;
            auto alpha_beta = [&](const auto& p){
                auto u  = linalgebra::Sub()(p, p0);
                calc_t r1 = (calc_t)linalgebra::InnerProduct()(e1, u);
                calc_t r2 = (calc_t)linalgebra::InnerProduct()(e2, u);
                calc_t alpha = (r1 * gram22 - r2 * gram12) / det_gram;
                calc_t beta  = (gram11 * r2 - gram12 * r1) / det_gram;
                return std::make_pair(alpha,beta);
            };
            calc_t max_alpha = 0;
            calc_t max_beta = 0;
            for(uint64_t i=0;i<pl.number_vertices();++i){
                auto point = linalgebra::as_vector<DIM,true,VALUE_T>(
                            pl.vertices()[i].data());
                if(i>2){
                    auto p_p0 = linalgebra::Sub()(point,p0);
                    calc_t point_gram_1p = (calc_t)linalgebra::InnerProduct()(e1, p_p0);
                    calc_t point_gram_2p = (calc_t)linalgebra::InnerProduct()(e2, p_p0);
                    calc_t point_gram_pp = (calc_t)linalgebra::InnerProduct()(p_p0, p_p0);
                    calc_t det_3gram = gram11*(gram22*point_gram_pp-point_gram_2p*point_gram_2p) -
                        gram12*(gram12*point_gram_pp-point_gram_2p*point_gram_1p)+
                        point_gram_1p*(gram12*point_gram_2p-gram22*point_gram_1p);
                    auto loc_max = std::max({max_gram,point_gram_1p,point_gram_2p,point_gram_pp,calc_t(1)});
                    if(std::abs(det_3gram) > std::numeric_limits<calc_t>::epsilon()
                                *loc_max*loc_max*loc_max)
                        return return_t::not_planar();
                }
                auto next_point = linalgebra::as_vector<DIM,true,VALUE_T>(
                            pl.vertices()[(i+1)%pl.number_vertices()].data());
                auto ab1 = alpha_beta(point);
                max_alpha = std::max(std::abs(ab1.first),max_alpha);
                max_beta = std::max(std::abs(ab1.second),max_beta);
                auto ab2 = alpha_beta(next_point);
                wise_value+= ab1.first*ab2.second-ab2.first*ab1.second;
            }
            return return_t::from_wise(wise_value,
                    std::numeric_limits<calc_t>::epsilon()*
                    std::max(max_alpha,calc_t(1))*
                    std::max(max_beta,calc_t(1))*
                    (calc_t)pl.number_vertices());
        }
    }
    
    template<std::size_t DIM1,std::size_t DIM2,
        typename VALUE_T1,typename VALUE_T2,typename DOMAIN>
    bool coplanar(const BasicPolyline<DIM1,VALUE_T1,DOMAIN>& polyline,
            const Line<DIM2,VALUE_T2,DOMAIN>& line)
    {
        if constexpr(osterlib::Max<DIM1,DIM2>::value<3)
            return true;
        else{
            if(polyline.number_segments()<1)
                return true;
            else{
                for(uint64_t i = 0;i<polyline.number_segments();++i)
                    if(!exec<Coplanar,osterlib::Max<DIM1,DIM2>::value>(
                            Line<DIM1,DOMAIN,VALUE_T1>(polyline.vertices()[i],polyline.vertices()[i+1])))
                        return false;
                return true;
            }
        }
    }

    template<std::size_t DIM1,std::size_t DIM2,
        typename VALUE_T1,typename VALUE_T2,typename DOMAIN>
    bool coplanar(const Line<DIM1,VALUE_T1,DOMAIN>& line,
            const BasicPolyline<DIM2,VALUE_T2,DOMAIN>& polyline)
    {
        return coplanar(line,polyline);
    }

    template<std::size_t DIM1,std::size_t DIM2,
        typename VALUE_T1,typename VALUE_T2,typename DOMAIN>
    bool coplanar(const BasicPolyline<DIM1,VALUE_T1,DOMAIN>& pl1,
            const BasicPolyline<DIM2,VALUE_T2,DOMAIN>& pl2)
    {
        if constexpr(osterlib::Max<DIM1,DIM2>::value<3)
            return true;
        else{
            if(pl1.number_segments()<1 || pl2.number_segments()<1)
                return true;
            else{
                for(uint64_t i=0;i<pl1.number_segments();++i){
                    if(!exec<Coplanar>(pl2,Line<DIM1,DOMAIN,VALUE_T1>(
                        pl1.vertices()[i],pl1.vertices()[i+1])))
                        return false;
                }
                return true;
            }
        }
    }
}