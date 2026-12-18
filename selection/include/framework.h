/**
 * @file framework.h
 * @brief Header file declaring the components of the SPINE analysis framework.
 * @details This file contains the header declarations of the SPINE analysis
 * framework. The framework is designed to be modular and extensible, allowing
 * for easy integration and applications of cuts and variables.
 * @author mueller@fnal.gov
 * @author rvizarr@fnal.gov
 */
#ifndef FRAMEWORK_H
#define FRAMEWORK_H
#include <map>
#include <vector>
#include <string>
#include <functional>
#include <stdexcept>
#include <type_traits>
#include <memory>
#include <utility>

#include "sbnana/CAFAna/Core/MultiVar.h"
#include "sbnana/CAFAna/Core/SpectrumLoader.h"
#include "sbnanaobj/StandardRecord/SREnums.h"
#include "configuration.h"

/**
 * @brief Type aliases for the event types used in the framework.
 * @details These type aliases are used to simplify the code and make it
 * easier to read. The TType and RType are used to represent the "true" and
 * "reco" event types, respectively. Both refer to a "Proxy" wrapped object.
 */
using TType = caf::SRInteractionTruthDLPProxy;
using RType = caf::SRInteractionDLPProxy;
using MCTruth = caf::Proxy<caf::SRTrueInteraction>;
using TParticleType = caf::Proxy<caf::SRParticleTruthDLP>;
using RParticleType = caf::Proxy<caf::SRParticleDLP>;
using EventType = caf::Proxy<caf::StandardRecord>;
using SpillType = caf::Proxy<caf::SRBNBInfo>;

using NamedSpillMultiVar = std::pair<std::string, ana::SpillMultiVar>;

// Set a sensible default for a no-match scenario.
constexpr size_t kNoMatch = std::numeric_limits<size_t>::max();
constexpr double kNoMatchValue = std::numeric_limits<double>::quiet_NaN();

/**
 * @brief Composite view presenting a reco interaction alongside its matched
 * true interaction.
 * @details MatchedInteraction is the argument type passed to cuts registered
 * with RegistrationScope::Matched.  The @c reco member is always a valid
 * reference.  The @c truth pointer is non-null only when a SPINE-level
 * reco-truth match exists; cut implementations should return @c false
 * (or an appropriate default) when @c truth is @c nullptr.
 *
 * In @c mode="reco" the primary object is the reconstructed interaction and
 * @c truth points at the matched true interaction (if any).  In
 * @c mode="true" the roles are mirrored: @c reco holds the matched
 * reconstructed interaction and @c truth points at the looped true
 * interaction.
 */
struct MatchedInteraction
{
    const RType & reco;   ///< reconstructed interaction (always valid)
    const TType * truth;  ///< matched true interaction, or nullptr if unmatched
};
/**
 * @namespace context
 * @brief Namespace for storing the current event context.
 * @details This namespace is intended to be used for storing the current event
 * context, which includes pointers to the current true and reco interactions
 * and the current detector. This allows for cuts and variables to access the
 * current event context without needing to pass it explicitly as an argument.
 */
namespace context
{
    const TType * current_true = nullptr;
    const RType * current_reco = nullptr;
    caf::Det_t current_detector = caf::Det_t::kUNKNOWN;
}

//-----------------------------------------------------------------------------
// 1) Generic registry template
//-----------------------------------------------------------------------------
/**
 * @brief A singleton registory mapping string names to callables.
 * @details This class is a singleton that maps string names to callable
 * functions. Its primary use is to allow for TOML-based lookup of functions
 * to be called in the analysis framework.
 * @tparam ValueT The type of the value to be registered. This can be a function
 * pointer, a lambda, or any other callable type.
 */
template<typename ValueT>
class Registry
{
    public:
        /**
         * @brief Get the singleton instance of the Registry.
         * @details This function returns a reference to the singleton instance
         * of the Registry. The instance is created on the first call to this
         * function.
         * @return A reference to the singleton instance of the Registry.
         */
        static Registry & instance();

        /**
         * @brief Check if a function is registered under the specified name.
         * @details This function checks if a function is registered under the
         * specified name. This is intended to be used both to make sure that
         * lookups are not done on unregistered functions and to ensure that a
         * name is not reused.
         * @param name The name to check.
         * @return A boolean value indicating whether the function is registered.
         */
        bool is_registered(const std::string & name) const;

        /**
         * @brief Register under the specified name.
         * @details This function registers under the specified name. The name
         * is used to identify the function in the TOML-based configuration
         * file.
         * @param name The name to register the function under.
         * @param fn The function to register.
         * @throw std::runtime_error if the function is already registered.
         */
        void register_fn(const std::string & name, ValueT fn);

        /**
         * @brief Retrieve a previously registered function by name.
         * @details This function retrieves a previously registered function by
         * name. The name is used to identify the function in the TOML-based
         * configuration file.
         * @param name The name of the function to retrieve.
         * @return A copy of the registered Fn. 
         * @throw std::runtime_error if the function is not registered.
         */
        ValueT get(const std::string & name);

        private:
        /**
         * @brief The registry of functions.
         * @details This is a map of function names to function pointers. The
         * function names are used to identify the functions in the TOML-based
         * configuration file.
         */
        std::map<std::string, ValueT> registry_;
};

//-----------------------------------------------------------------------------
// 2) Raw function registries
//-----------------------------------------------------------------------------
/**
 * @brief Alias for raw Cut functions with signature bool(const EventT&).
 */
template<typename EventT>
using CutFn = std::function<bool(const EventT&)>;

/**
 * @brief Alias for raw Variable functions with signature double(const EventT&).
 */
template<typename EventT>
using VarFn = std::function<double(const EventT&)>;

/**
 * @brief Alias for Selector functions with signature size_t(const EventT&).
 */
template<typename EventT>
using SelectorFn = std::function<size_t(const EventT&)>;

/**
 * @brief Ordered list of category definitions.
 * @details Each entry pairs a true-level cut (applied to TType) with an
 * MCTruth-level cut. Categories are tested in order and the index of the
 * first match is emitted as the branch value.
 */
using CategoryFns = std::vector<std::pair<CutFn<TType>, CutFn<MCTruth>>>;

//-----------------------------------------------------------------------------
// 3) Factory function registries
//-----------------------------------------------------------------------------
/**
 * @brief A factory function: given params, returns a CutFn<EventT>
 */
template<typename EventT>
using CutFactory = std::function<CutFn<EventT>(const std::vector<double>&)>;

template<typename EventT>
using CutFactoryRegistry = Registry<CutFactory<EventT>>;

/**
 * @brief A factory function: given params, returns a VarFn<EventT>
 */
template<typename EventT>
using VarFactory = std::function<VarFn<EventT>(const std::vector<double>&)>;

template<typename EventT>
using VarFactoryRegistry = Registry<VarFactory<EventT>>;

/**
 * @brief A factory function: given params, returns a SelectorFn<EventT>
 */
template<typename EventT>
using SelectorFactory = std::function<SelectorFn<EventT>(const std::vector<double>&)>;

template<typename EventT>
using SelectorFactoryRegistry = Registry<SelectorFactory<EventT>>;

//-----------------------------------------------------------------------------
// 4) Biselector and Bivariable function registries
//-----------------------------------------------------------------------------
/**
 * @brief Alias for BiSelector functions with signature
 * std::pair<size_t, size_t>(const EventT&).
 */
template<typename EventT>
using BiSelectorFn = std::function<std::pair<size_t, size_t>(const EventT&)>;

/**
 * @brief A factory function: given params, returns a BiSelectorFn<EventT>
 */
template<typename EventT>
using BiSelectorFactory = std::function<BiSelectorFn<EventT>(const std::vector<double>&)>;

template<typename EventT>
using BiSelectorFactoryRegistry = Registry<BiSelectorFactory<EventT>>;

/**
 * @brief Alias for BiVariable functions with signature
 * double(const ParticleT&, const ParticleT&).
 */
template<typename ParticleT>
using BiVarFn = std::function<double(const ParticleT&, const ParticleT&)>;

/**
 * @brief A factory function: given params, returns a BiVarFn<ParticleT>
 */
template<typename ParticleT>
using BiVarFactory = std::function<BiVarFn<ParticleT>(const std::vector<double>&)>;

template<typename ParticleT>
using BiVarFactoryRegistry = Registry<BiVarFactory<ParticleT>>;

/**
 * @brief Bind a function to a specific parameter set.
 * @details This function binds a function to a specific parameter set. It uses
 * std::is_invocable_v to check if the function can accept a vector of
 * parameters; if so, it binds the function with the parameters. In either
 * case, it returns a std::function<ValueT(const EventT&)> that can be used to
 * apply the function to an event.
 * @tparam F The function to bind.
 * @tparam EventT The type of event: @ref TType or @ref RType.
 * @tparam ValueT The return type of the function.
 * @param pars The parameters to bind to the function.
 * @return A std::function<ValueT(const EventT&)> that applies the cut to an
 * event.
 */
template<auto F, typename EventT, typename ValueT>
inline std::function<ValueT(const EventT&)> bind(const std::vector<double>& pars)
{
    if constexpr(std::is_invocable_v<decltype(F), const EventT&, const std::vector<double>&>)
        return [pars](const EventT& e){ return F(e, pars); };
    else
        return [=](const EventT& e){ return F(e); };
}

/**
 * @brief Bind a bivariable function to a specific parameter set.
 * @details This function binds a bivariable function (which takes two particles)
 * to a specific parameter set. It uses std::is_invocable_v to check if the
 * function can accept a vector of parameters.
 * @tparam F The function to bind.
 * @tparam ParticleT The type of particle.
 * @param pars The parameters to bind to the function.
 * @return A BiVarFn<ParticleT> that applies the bivariable to a pair of particles.
 */
template<auto F, typename ParticleT>
inline BiVarFn<ParticleT> bind_bivar(const std::vector<double>& pars)
{
    if constexpr(std::is_invocable_v<decltype(F), const ParticleT&, const ParticleT&, const std::vector<double>&>)
        return [pars](const ParticleT& a, const ParticleT& b){ return F(a, b, pars); };
    else
        return [=](const ParticleT& a, const ParticleT& b){ return F(a, b); };
}

/**
 * @brief Scope for registration macros
 * @details This enum class defines the scope of registration for cuts and
 * variables. It can be either "true", "reco," "both," "mctruth," or "event".
 * This is used in the registration macros to determine which type of object
 * the cut or variable can be reasonably applied to.
 */
enum class RegistrationScope { True, Reco, Both, MCTruth,
                               TrueParticle, RecoParticle, BothParticle,
                               Event, Spill, Matched };

// Register a cut with scope, auto‐detecting its signature
#define REGISTER_CUT_SCOPE(scope, name, fn)                                                \
namespace                                                                                  \
{                                                                                          \
    const bool _reg_cut_##name = []{                                                       \
        if constexpr((scope)==RegistrationScope::True || (scope)==RegistrationScope::Both) \
            CutFactoryRegistry<TType>::instance().register_fn(                             \
                "true_" #name, bind<+fn<TType>, TType, bool>                               \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::Reco || (scope)==RegistrationScope::Both) \
            CutFactoryRegistry<RType>::instance().register_fn(                             \
                "reco_" #name, bind<+fn<RType>, RType, bool>                               \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::TrueParticle || (scope)==RegistrationScope::BothParticle) \
            CutFactoryRegistry<TParticleType>::instance().register_fn(                     \
                "true_particle_" #name, bind<+fn<TParticleType>, TParticleType, bool>      \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::RecoParticle || (scope)==RegistrationScope::BothParticle) \
            CutFactoryRegistry<RParticleType>::instance().register_fn(                     \
                "reco_particle_" #name, bind<+fn<RParticleType>, RParticleType, bool>      \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::Event)                                    \
            CutFactoryRegistry<EventType>::instance().register_fn(                         \
                "event_" #name, bind<+fn<EventType>, EventType, bool>                      \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::Spill)                                    \
            CutFactoryRegistry<SpillType>::instance().register_fn(                         \
                "spill_" #name, bind<+fn<SpillType>, SpillType, bool>                      \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::Matched)                                  \
            CutFactoryRegistry<MatchedInteraction>::instance().register_fn(                \
                "matched_" #name, bind<+fn<MatchedInteraction>, MatchedInteraction, bool>  \
            );                                                                             \
        /* GENIE-level cuts, looked up as "mctruth_<name>" in framework.cc. Added   */     \
        /* upstream in cbdd6d4; lost here in a develop merge (restored 2026-12-18). */     \
        if constexpr((scope)==RegistrationScope::MCTruth)                                  \
            CutFactoryRegistry<MCTruth>::instance().register_fn(                           \
                "mctruth_" #name, bind<+fn<MCTruth>, MCTruth, bool>                        \
            );                                                                             \
        return true;                                                                       \
    }();                                                                                   \
}                                                                                          \
REGISTER_VAR_SCOPE(scope, name, fn) // Register the variable with the same scope

// Register a variable with scope, auto‐detecting its signature
#define REGISTER_VAR_SCOPE(scope, name, fn)                                                \
namespace                                                                                  \
{                                                                                          \
    const bool _reg_var_##name = []{                                                       \
        if constexpr((scope)==RegistrationScope::True || (scope)==RegistrationScope::Both) \
            VarFactoryRegistry<TType>::instance().register_fn(                             \
                "true_" #name, bind<fn<TType>, TType, double>                              \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::Reco || (scope)==RegistrationScope::Both) \
            VarFactoryRegistry<RType>::instance().register_fn(                             \
                "reco_" #name, bind<fn<RType>, RType, double>                              \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::MCTruth)                                  \
            VarFactoryRegistry<MCTruth>::instance().register_fn(                           \
                "true_" #name, bind<fn<MCTruth>, MCTruth, double>                          \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::TrueParticle || (scope)==RegistrationScope::BothParticle) \
            VarFactoryRegistry<TParticleType>::instance().register_fn(                     \
                "true_particle_" #name, bind<fn<TParticleType>, TParticleType, double>     \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::RecoParticle || (scope)==RegistrationScope::BothParticle) \
            VarFactoryRegistry<RParticleType>::instance().register_fn(                     \
                "reco_particle_" #name, bind<fn<RParticleType>, RParticleType, double>     \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::Event)                                    \
            VarFactoryRegistry<EventType>::instance().register_fn(                         \
                "event_" #name, bind<fn<EventType>, EventType, double>                     \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::Matched)                                  \
            VarFactoryRegistry<MatchedInteraction>::instance().register_fn(                \
                "matched_" #name, bind<fn<MatchedInteraction>, MatchedInteraction, double> \
            );                                                                             \
        return true;                                                                       \
    }();                                                                                   \
}

// Register a selector for use in selecting a single particle within an
// interaction.
#define REGISTER_SELECTOR(name, fn)                                                        \
namespace                                                                                  \
{                                                                                          \
    const bool _reg_selector_##name = []{                                                  \
        SelectorFactoryRegistry<TType>::instance().register_fn(                            \
            "true_" #name, bind<fn<TType>, TType, size_t>                                  \
        );                                                                                 \
        SelectorFactoryRegistry<RType>::instance().register_fn(                            \
            "reco_" #name, bind<fn<RType>, RType, size_t>                                  \
        );                                                                                 \
        return true;                                                                       \
    }();                                                                                   \
}

// Register a biselector for use in selecting a pair of particles within an
// interaction.
#define REGISTER_BISELECTOR(name, fn)                                                      \
namespace                                                                                  \
{                                                                                          \
    const bool _reg_biselector_##name = []{                                                \
        BiSelectorFactoryRegistry<TType>::instance().register_fn(                          \
            "true_biselector_" #name, bind<fn<TType>, TType, std::pair<size_t, size_t>>    \
        );                                                                                 \
        BiSelectorFactoryRegistry<RType>::instance().register_fn(                          \
            "reco_biselector_" #name, bind<fn<RType>, RType, std::pair<size_t, size_t>>    \
        );                                                                                 \
        return true;                                                                       \
    }();                                                                                   \
}

// Register a bivariable with scope.
#define REGISTER_BIVAR_SCOPE(scope, name, fn)                                              \
namespace                                                                                  \
{                                                                                          \
    const bool _reg_bivar_##name = []{                                                     \
        if constexpr((scope)==RegistrationScope::TrueParticle || (scope)==RegistrationScope::BothParticle) \
            BiVarFactoryRegistry<TParticleType>::instance().register_fn(                   \
                "true_bivar_" #name, bind_bivar<fn<TParticleType>, TParticleType>          \
            );                                                                             \
        if constexpr((scope)==RegistrationScope::RecoParticle || (scope)==RegistrationScope::BothParticle) \
            BiVarFactoryRegistry<RParticleType>::instance().register_fn(                   \
                "reco_bivar_" #name, bind_bivar<fn<RParticleType>, RParticleType>          \
            );                                                                             \
        return true;                                                                       \
    }();                                                                                   \
}

/**
 * @brief Operation mode for iteration over data products.
 * @details This enum class defines the operation mode for iteration over data
 * products. It can be either "true," "reco," or "Event". This is used in the
 * @ref construct function to determine the object to broadcast the selection
 * over.
 */
enum class Mode { True = 0, Reco = 1, Event = 2 };

/**
 * @brief Build a single SpillMultiVar for a single branch variable.
 * @details Applies the sequence of Cuts from @p cuts to select events, then
 * computes the variable as defined by @p var. Handles "true" and "reco" types
 * by prefixing the branch name and selecting the appropriate event types.
 * @param cuts Vector of [[tree.cut]] subtables with fields:
 *        - name:       string (base cut name)
 *        - type:       string ("true" or "reco")
 *        - parameters: array of floats (parameters for the cut)
 * @param var [[tree.variable]] subtable with fields:
 *        - name:       string (base variable name)
 *        - type:       string ("true" or "reco")
 *        - parameters: array of floats (parameters for the variable)
 * @param mode The mode to use for the main loop ("true" or "reco").
 * @param override_type The type to use for the variable ("true" or "reco").
 * @param ismc A boolean indicating whether the data is MC (true) or not (false).
 * @return A NamedSpillMultiVar object that applies the cuts and computes the variable.
 * @throw std::runtime_error if a function is not registered.
 */
NamedSpillMultiVar construct(const std::vector<cfg::ConfigurationTable> & cuts,
                             const cfg::ConfigurationTable & var,
                             const std::string & mode,
                             const std::string & override_type = "",
                             const bool ismc = true);

/**
 * @brief Helper method for constructing a SpillMultiVar object.
 * @details This function is used to construct a SpillMultiVar object from
 * the parameter Cut and Variable objects. It is intended to be called by the
 * @ref construct function.
 * @tparam CutsOn The type (TType or RType) that the cut is applied to. This
 * also determines which type of object is iterated over in the loop. E.g.,
 * if CutsOn is TType, the loop iterates over the true events and applies
 * the cuts on truth information.
 * @tparam CompsOn The type (TType or RType) that is complementary to CutsOn
 * and is used to partition the events. This can be used, for example, to set
 * a truth cut on reco events passing the CutsOn cuts.
 * @tparam PCutsOn The type (TParticleType or RParticleType) that the cuts are
 * applied to at the single-particle level. This is applied if and only if the
 * VarOn type is a particle type (TParticleType or RParticleType). Additionally,
 * this is restricted to be the same "truth" type as CutsOn, i.e., if CutsOn is
 * TType, then PCutsOn must be TParticleType.
 * @tparam VarOn The type (TType or RType) that the variable is applied to.
 * @param cuts The callable that implements the cuts on the broadcast branch.
 * @param comps The callable that implements the cuts on the selected branch.
 * This is wrapped by std::optional to allow for the case where no
 * complementary cuts are applied.
 * @param pcuts The callable that implements the cuts on the single-particles.
 * @param var The callable that implements the variable on the selected branch.
 * @param event_cut The callable that implements the event cut.
 * @param ismc A boolean indicating whether the data is MC (true) or not (false).
 * @param mctruth_cut The callable that implements GENIE generator-level cuts,
 *        applied per-interaction via sr->mc.nu[i.nu_id] when a valid neutrino
 *        index exists. Allows MCTruth-scoped cuts to be composed alongside
 *        SPINE truth-level cuts. This is wrapped by std::optional to allow for
 *        the case where no GENIE cuts are applied or when running on data.
 * @param matched_cut An optional cut applied to a @ref MatchedInteraction that
 *        bundles both the reco and its matched true interaction.  Non-null only
 *        when the TOML configuration contains @c type="matched" cuts.
 * @return A SpillMultiVar object that applies the cuts and computes the variable.
 */
template<typename CutsOn, typename CompsOn, typename PCutsOn, typename VarOn>
ana::SpillMultiVar spill_multivar_helper(
    const CutFn<CutsOn> & cuts,
    const std::optional<CutFn<CompsOn>> & comps,
    const CutFn<PCutsOn> & pcuts,
    const VarFn<VarOn> & var,
    const CutFn<EventType> & event_cut,
    const std::optional<CutFn<MCTruth>> & mctruth_cut,
    const bool ismc = true,
    const std::optional<CutFn<MatchedInteraction>> & matched_cut = std::nullopt
);

/**
 * @brief Helper method for constructing a SpillMultiVar object when run in the
 * "event" mode.
 * @details This function is used to construct a SpillMultiVar object from
 * a event variable. It is intended to be called by the @ref construct function
 * when the mode is "event". 
 * @param cut The callable that implements the event cut.
 * @param var The callable that implements the event variable.
 * @return A SpillMultiVar object that applies the cuts and computes the event
 * variable.
 */
ana::SpillMultiVar spill_multivar_helper(const CutFn<EventType> & cut, const VarFn<EventType> & var);

/**
 * @brief Construct the "true_category" SpillMultiVar for a given tree.
 * @details Parses @p cuts into per-type cut functions, then builds a
 * SpillMultiVar that iterates over interactions in the given @p mode,
 * applies all tree-level cuts, and assigns each surviving interaction the
 * index of the first matching entry in @p categories (or NaN if none match).
 * Supports cut types: "true", "reco", "mctruth", "event".
 * @param cuts  Vector of [[tree.cut]] subtables.
 * @param categories  Ordered list of (TType cut, MCTruth cut) pairs built
 *        from the [[category]] configuration.
 * @param mode  Iteration mode: "true" loops over dlp_true, "reco" over dlp.
 * @param ismc  Whether this sample is MC; gates application of true-level
 *        complementary cuts in reco mode.
 * @return A NamedSpillMultiVar with name "true_category".
 */
NamedSpillMultiVar construct_category(const std::vector<cfg::ConfigurationTable> & cuts,
                                      const CategoryFns & categories,
                                      const std::string & mode,
                                      bool ismc);

/**
 * @brief Helper method for constructing a set of SpillMultiVar objects that
 * track the exposure information for a given set of cuts.
 * @details Some cuts also need to decrement exposure information, e.g., the
 * detector was "not sensitive" to the interaction for some detector/spill
 * related reason. This function constructs a set of SpillMultiVar objects
 * that track the exposure information for a given set of cuts.
 * @param cuts The cuts that are applied in the selection.
 * @return A vector of NamedSpillMultiVar objects that track the exposure
 * information for the given cuts.
 */
std::vector<NamedSpillMultiVar> construct_exposure_vars(const std::vector<cfg::ConfigurationTable> & cuts);

std::unique_ptr<ana::SpectrumLoader> getLoader(const std::string* file_path);

#endif // FRAMEWORK_H