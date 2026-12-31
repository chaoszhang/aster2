#ifndef AI_BOUNDARY_HPP
#define AI_BOUNDARY_HPP

#include "common.hpp"

namespace ai_maintained {
    // External file / user data problem (not a bug in code)
    struct UserInputError : std::runtime_error {
        using std::runtime_error::runtime_error;
    };

    // Precondition violated by caller code outside ai_maintained
    struct CallerInputError : std::logic_error {
        using std::logic_error::logic_error;
    };
}

namespace ai_boundary {
    struct ContractError : std::logic_error {
        using std::logic_error::logic_error;
    };

    inline void require_caller(bool cond, char const* msg) {
        if (!cond) throw ai_maintained::CallerInputError(msg);
    }

    inline void require_post(bool cond, char const* msg) {
        if (!cond) throw ContractError(msg);
    }

    struct NoopHook {
        template<typename... T> void operator()(T const&...) const noexcept {}
    };

    template<typename Fn, typename Pre = NoopHook, typename Post = NoopHook>
    decltype(auto) invoke(
        std::string_view module,
        Fn&& fn,
        Pre&& pre = {},
        Post&& post = {},
        std::string_view context = {},
        std::source_location caller = std::source_location::current()) noexcept
    {
        try {
            std::forward<Pre>(pre)(); // 1. Human-owned caller precondition
            if constexpr (std::is_void_v<std::invoke_result_t<Fn>>) {
                std::forward<Fn>(fn)();
                std::forward<Post>(post)();
                return;
            }
            else {
                decltype(auto) out = std::forward<Fn>(fn)();
                std::forward<Post>(post)(out); // 2. Human-owned AI postcondition
                return out;
            }
        }
        catch (ai_maintained::UserInputError const& e) {
            common::LogInfo err(-99);
            err.log() << "Input error in " << module
                << (context.empty() ? "" : " [") << context << (context.empty() ? "" : "]")
                << ": " << e.what() << std::endl;
            std::exit(1);
        }
        catch (ai_maintained::CallerInputError const& e) {
            common::LogInfo err(-99);
            err.log() << "[CALLER PRECONDITION BUG] "
                << caller.file_name() << ":" << caller.line() << " (" << caller.function_name() << ") -> "
                << module << ": " << e.what() << "\n" << common::BUG_REPORT << std::endl;
            std::exit(3);
        }
        catch (ContractError const& e) {
            common::LogInfo err(-99);
            err.log() << "[AI_MAINTAINED POSTCONDITION BUG] " << module
                << " (called from " << caller.file_name() << ":" << caller.line() << ")"
                << " violated postcondition: " << e.what() << "\n" << common::BUG_REPORT << std::endl;
            std::exit(2);
        }
        catch (std::exception const& e) {
            common::LogInfo err(-99);
            err.log() << "[AI_MAINTAINED INTERNAL BUG] Unhandled " << typeid(e).name() << " in " << module
                << " (called from " << caller.file_name() << ":" << caller.line() << "): "
                << e.what() << "\n" << common::BUG_REPORT << std::endl;
            std::exit(2);
        }
        catch (...) {
            common::LogInfo err(-99);
            err.log() << "[AI_MAINTAINED INTERNAL BUG] Unknown exception in " << module
                << " (called from " << caller.file_name() << ":" << caller.line() << ")\n"
                << common::BUG_REPORT << std::endl;
            std::exit(2);
        }
    }
}

#endif // !AI_BOUNDARY_HPP