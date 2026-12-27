#pragma once
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <limits>
#include <cmath>

namespace geometry{
    namespace properties{
        template<uint64_t DIM,typename DOMAIN>
        class Planarity{
            public:
            enum class State:uint8_t{
                NonPlanar,
                Degenerate,
                CW,
                CCW
            };
            private:
            State state_;
            Planarity(State s):state_(s){}
            public:
            static Planarity not_planar() { return Planarity(State::NonPlanar); }
            static Planarity degenerate() { return Planarity(State::Degenerate); }
            template<typename WISE_VT,
                std::enable_if_t<std::is_arithmetic_v<WISE_VT> &&
                            std::is_signed_v<WISE_VT>,int> = 0>
            static Planarity from_wise(WISE_VT w, WISE_VT threshold = 0){
                if(w > threshold)
                    return Planarity(State::CCW);
                if(w < -threshold)
                    return Planarity(State::CW);
                return degenerate();
            }
            bool is_planar()   const noexcept {
                return state_ != State::NonPlanar;
            }
            bool is_degenerate() const noexcept {
                return state_ == State::Degenerate;
            }
            bool clockwise()   const noexcept {
                return state_ == State::CW;
            }
            int8_t wise()      const noexcept {
                switch(state_){
                    case State::CCW: return 1;
                    case State::CW: return -1;
                    default: return 0; 
                }
            }
        };
    }
}