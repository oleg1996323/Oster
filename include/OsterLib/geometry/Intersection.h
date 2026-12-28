#pragma once
#include <cstdint>
#include <array>
#include "Point.h"

namespace geometry{
    template<typename DOMAIN,uint64_t DIMENSIONS>
    class Intersection{
        uint64_t id_1_;
        uint64_t id_2_;
        long double first_ratio_{};
        long double second_ratio_{};
        Point<DOMAIN,DIMENSIONS> point_;

        template<typename VALUE_T>
        static long double line_intersection_ratio(const Point<DOMAIN,DIMENSIONS>& point
                            ,const BasicLine<DIMENSIONS,DOMAIN,VALUE_T>& line) noexcept{
            auto seg_beg = linalgebra::as_vector(line.first().data());
            auto seg_end = linalgebra::as_vector(line.second().data());
            auto seg_dir = linalgebra::Sub()(seg_end,seg_beg);
            auto t = linalgebra::InnerProduct()(
                linalgebra::Sub()(linalgebra::as_vector(point.data()),seg_beg),seg_dir)/
                    linalgebra::InnerProduct()(seg_dir,seg_dir);
            return t;
        }
        public:
        template<typename VAL1,typename VAL2>
        Intersection(Point<DOMAIN,DIMENSIONS> point,
                uint64_t id_1,uint64_t id_2,
                const BasicLine<DIMENSIONS,DOMAIN,VAL1>& line1,
                const BasicLine<DIMENSIONS,DOMAIN,VAL2>& line2) noexcept:
            id_1_(id_1),id_2_(id_2),
            first_ratio_(line_intersection_ratio(point,line1)),
            second_ratio_(line_intersection_ratio(point,line2)),
            point_(std::move(point)){}
        Intersection(Point<DOMAIN,DIMENSIONS> point,
                uint64_t id_1,uint64_t id_2,
                long double t1,
                long double t2) noexcept:
            id_1_(id_1),id_2_(id_2),
            first_ratio_(t1),
            second_ratio_(t2),
            point_(std::move(point)){}
        Intersection(const Intersection& other) noexcept = default;
        Intersection(Intersection&& other) noexcept = default;
        Intersection& operator=(const Intersection& other) noexcept = default;
        Intersection& operator=(Intersection&& other) noexcept = default;
        const Point<DOMAIN,DIMENSIONS>& point() const noexcept{
            return point_;
        }
        uint64_t first_elem_id() const noexcept{
            return id_1_;
        }
        uint64_t second_elem_id() const noexcept{
            return id_2_;
        }
        void first_elem_id(uint64_t val) noexcept{
            id_1_ = val;
        }
        void second_elem_id(uint64_t val) noexcept{
            id_2_ = val;
        }
        long double first_ratio() const noexcept{
            return first_ratio_;
        }
        long double second_ratio() const noexcept{
            return second_ratio_;
        }
        void first_ratio(long double val) noexcept{
            first_ratio_ = val;
        }
        void second_ratio(long double val) noexcept{
            second_ratio_ = val;
        }
    };
}