#include "fusion/types.hpp"

namespace fusion {

const char* to_string(Status s) {
    switch (s) {
        case Status::Ok: return "ok";
        case Status::Initialized: return "initialized";
        case Status::NotInitialized: return "not initialized";
        case Status::BadInput: return "bad input";
        case Status::BadDt: return "bad dt";
        case Status::Gated: return "gated";
    }
    return "?";
}

}  // namespace fusion
