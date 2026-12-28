#pragma once
#include <cstdint>
#include "OsterLib/geometry/BasicGeometry.h"
#include "OsterLib/linalgebra/Strategy.h"
#include "OsterLib/geometry/Point.h"

namespace geometry{
    template<uint64_t DIMENSIONS,typename DOMAIN,typename VALUE_T>
    class BasicStraight:public BasicGeometry<false,DIMENSIONS,DOMAIN>{
        linalgebra::Vector<DIMENSIONS,false,VALUE_T> basis_;
        BasicPoint<DIMENSIONS,DOMAIN,VALUE_T> origin_;
        public:
        BasicStraight() = default;
        BasicStraight(const BasicStraight& other):
            basis_(other.basis_){}
        BasicStraight(BasicStraight&& other):
            basis_(std::move(other.basis_)){}
        BasicStraight& operator=(const BasicStraight& other){
            if(&other!=this){
                basis_ = other.basis_;
            }
            return *this;
        }
        BasicStraight& operator=(BasicStraight&& other) noexcept{
            if(&other!=this){
                basis_=std::move(other.basis_);

            }
            return *this;
        }
        const linalgebra::Vector<DIMENSIONS,false,VALUE_T>& basis() const noexcept{
            return basis_;
        }
        linalgebra::Vector<DIMENSIONS,false,VALUE_T>& basis() noexcept{
            return basis_;
        }
        void basis(const linalgebra::Vector<DIMENSIONS,false,VALUE_T>& basis) const noexcept{
            basis_ = basis;
        }
        void basis(linalgebra::Vector<DIMENSIONS,false,VALUE_T>&& basis) noexcept{
            basis_ = std::move(basis);
        }
        const BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>& origin() const noexcept{
            return origin_;
        }
        BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>& origin() noexcept{
            return origin_;
        }
        void origin(
            const BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>& origin) noexcept{
            origin_ = origin;
        }
        void origin(
            BasicPoint<DIMENSIONS,DOMAIN,VALUE_T>&& origin) noexcept{
            origin_ = std::move(origin);
        }
        bool is_valid() const noexcept{
            for(uint64_t i = 1;i<=basis_.ranks()[0];++i){
                if(std::abs(basis_[i])<std::numeric_limits<VALUE_T>::epsilon())
                    return false;
            }
            return true;
        }
    };

    template<uint64_t DIM,typename VALUE1_T, typename VALUE2_T,typename DOMAIN>
    std::vector<Intersection<DOMAIN,DIM>> intersections(
        const BasicStraight<DIM,DOMAIN,VALUE1_T>& straight1,
        const BasicStraight<DIM,DOMAIN,VALUE2_T>& straight2)
    {
        using value_result_t = std::common_type_t<VALUE1_T,VALUE2_T>;
        using max_prec_t = std::common_type_t<value_result_t,long double>;
        
        auto r = linalgebra::Sub()(linalgebra::as_vector(straight2.origin().data()),
                                    linalgebra::as_vector(straight1.origin().data()));
        auto d1_2 = linalgebra::InnerProduct()(straight1.basis(),
                                                straight1.basis());
        auto d2_2 = linalgebra::InnerProduct()(straight2.basis(),
                                                straight2.basis());
        auto d1_d2 = linalgebra::InnerProduct()(straight1.basis(),
                                                straight2.basis());                                                                
        auto dr1 = linalgebra::InnerProduct()(straight1.basis(),r);
        auto dr2 = linalgebra::InnerProduct()(straight2.basis(),r);
        auto div = (d1_2*d2_2-d1_d2*d1_d2);
        if(std::abs(div)<=
                    std::numeric_limits<max_prec_t>::epsilon()*
                    d1_2 * d2_2)
            return {};
        else{
            max_prec_t t1 = (dr1*d2_2-dr2*d1_d2)/div;
            max_prec_t t2 = (dr1*d1_d2-dr2*d1_2)/div;
            std::vector<Intersection<DOMAIN,DIM>> result;
            auto vector_point = linalgebra::Sum()
                        (linalgebra::Multiply()(straight1.basis(),t1),linalgebra::as_vector(straight1.origin().data()));
            BasicPoint<DIM,DOMAIN> point(std::move(vector_point));
            result.emplace_back(Intersection(point,0,0,t1,t2));
            // @todo
            // if constexpr(std::is_same_v<DOMAIN,Riemannian>){
            //     auto neg_point = Intersection(linalgebra::Sum()
            //         (linalgebra::Multiply()(straight1.basis(),-t1),straight1.origin()));
            //     result.emplace_back(Intersection(neg_point,0,0,-t1,-t2));
            // }
            return result;
        }
    }
}