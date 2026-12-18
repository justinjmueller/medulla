/**
 * @file variables.h
 * @brief Header file for definitions of analysis variables.
 * @details This file contains definitions of analysis variables which can be
 * used to extract information from interactions. Each variable is implemented
 * as a function which takes an interaction object as an argument and returns a
 * double. These are the building blocks for producing high-level plots of the
 * selected interactions.
 * @author mueller@fnal.gov
*/
#ifndef VARIABLES_H
#define VARIABLES_H
#define ELECTRON_MASS 0.5109989461
#define MUON_MASS 105.6583745
#define PION_MASS 139.57039
#define PROTON_MASS 938.2720813

#include "sbnanaobj/StandardRecord/Proxy/SRProxy.h"
#include "sbnanaobj/StandardRecord/SRInteractionDLP.h"
#include "sbnanaobj/StandardRecord/SRInteractionTruthDLP.h"
#include "sbnanaobj/StandardRecord/Proxy/EpilogFwd.h"

#include "include/particle_variables.h"
#include "include/particle_cuts.h"
#include "include/cuts.h"
#include "include/utilities.h"
#include "include/particle_utilities.h"
#include "include/selectors.h"
#include "include/biselectors.h"
#include "include/bivariables.h"
#include "framework.h"

/**
 * @brief Tree-level metadata flags set by main.cc before each tree is processed.
 * @details These globals allow interaction-level variable functions to reflect
 * per-tree properties (e.g. whether the tree is a data or signal tree) that
 * have no equivalent field on the interaction object itself.
 */
inline bool g_isdata   = false;
inline bool g_issignal = false;

/**
 * @namespace vars
 * @brief Namespace for organizing generic variables which act on interactions.
 * @details This namespace is intended to be used for organizing variables which
 * act on interactions. Each variable is implemented as a function which takes
 * an interaction object as an argument and returns a double. The function
 * should be templated on the type of interaction object if the variable is
 * intended to be used on both true and reconstructed interactions.
 * @note The namespace is intended to be used in conjunction with the
 * pvars namespace, which is used for organizing variables which act on single
 * particles.
 */
namespace vars
{
    /**
     * @brief Variable for the detector of the interaction.
     * @details The detector is set in the header of the parent
     * StandardRecord. A value of 1 corresponds to SBND, 2 to ICARUS,
     * 0 to unknown.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the detector of the interaction.
     */
    template<class T>
    double detector(const T & obj) { return context::current_detector; }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, detector, detector);

    /**
     * @brief Variable for the neutrino ID of the interaction.
     * @details This variable is intended to provide a unique identifier for
     * each parent neutrino within the event record. This number is assigned
     * starting at 0 for the first neutrino in the event and is incremented
     * for each subsequent neutrino. Non-neutrino interactions are assigned
     * a value of -1.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the neutrino ID.
     */
    template<class T>
    double neutrino_id(const T & obj) { return obj.nu_id; }
    REGISTER_VAR_SCOPE(RegistrationScope::True, neutrino_id, neutrino_id);

    /**
     * @brief Variable for the interaction ID.
     * @details This variable is intended to provide a unique identifier for
     * each interaction within the event record. This number is assigned
     * starting at 0 for the first interaction in the event and is incremented
     * for each subsequent interaction. This assignment is done upstream in the
     * SPINE reconstruction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the interaction ID.
     */
    template<class T>
    double interaction_id(const T & obj) { return obj.id; }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, interaction_id, interaction_id);

    /**
     * @brief Variable for the best-match IoU of the interaction.
     * @details The best-match IoU is the intersection over union of the
     * points belonging to a pair of reconstructed and true interactions. The
     * best-match IoU is calculated upstream in the SPINE reconstruction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the best-match IoU of the interaction.
     */
    template<class T>
    double iou(const T & obj)
    {
        if(obj.match_ids.size() > 0)
            return obj.match_overlaps[0];
        else 
            return PLACEHOLDERVALUE;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, iou, iou);

    /**
     * @brief Variable for the containment status of the interaction.
     * @details The containment status is determined upstream in the SPINE
     * reconstruction and is based on the set of all points in the interaction,
     * which must be contained within the volume of the TPC that created them.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the containment status of the interaction.
     */
    template<class T>
    double containment(const T & obj) { return cuts::containment_cut(obj); }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, containment, containment);

    /**
     * @brief Variable for the fiducial volume status of the interaction.
     * @details The fiducial volume status is determined upstream in the SPINE
     * reconstruction and is a requirement that the interaction vertex is within
     * the fiducial volume of the TPC.
     */
    template<class T>
    double fiducial(const T & obj) { return cuts::fiducial_cut(obj); }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, fiducial, fiducial);

    /**
     * @brief Variable for total visible energy of interaction.
     * @details This function calculates the total visible energy of the
     * interaction by summing the energy of all particles that are identified
     * as counting towards the final state of the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj interaction to apply the variable on.
     * @return the total visible energy of the interaction.
     */
    template<class T>
    double visible_energy(const T & obj)
    {
        double energy(0);
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                energy += pvars::energy(p);
                if(pvars::pid(p) == pvars::kProton) energy -= pvars::mass(p) - PROTON_BINDING_ENERGY;
            }
        }
        return energy/1000.0;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, visible_energy, visible_energy);

    /**
     * @brief Variable for total visible energy from the hadrons in interaction.
     * @details This function calculates the total visible energy of the hadrons
     * in an interaction by summing the energy of all protons that are identified
     * as counting towards the final state of the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj interaction to apply the variable on.
     * @return the total hardronic visible energy of the interaction in MeV.
     */
    template<class T>
    double hadronic_visible_energy(const T & obj)
    {
        double energy(0);
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                if(pvars::pid(p) == pvars::kProton) energy += pvars::energy(p) - pvars::mass(p) - PROTON_BINDING_ENERGY;
                if(pvars::pid(p) == pvars::kPion)   energy += pvars::energy(p);
            }
        }
        return energy;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, hadronic_visible_energy, hadronic_visible_energy);

    /**
     * @brief Variable for energy reconstruction assuming CCQE kinematics using
     * the lepton.
     * @details This function calculates the neutrino energy assuming CCQE
     * kinematics using the leading lepton in the interaction. The leading
     * lepton is defined as the highest kinetic energy electron or muon in the
     * interaction. If no electron or muon is found, the function returns
     * PLACEHOLDERVALUE. This does not check that the interaction is actually
     * QE-like.
     * @tparam T the type of interaction (true or reco).
     * @param obj interaction to apply the variable on.
     * @return the reconstructed neutrino energy assuming CCQE kinematics.
     */
    template<class T>
    double energy_qel(const T & obj)
    {
        size_t ei = selectors::leading_electron(obj);
        size_t mi = selectors::leading_muon(obj);
        size_t li = kNoMatch;

        if(ei != kNoMatch && mi != kNoMatch)
            li = (pvars::ke(obj.particles[ei]) > pvars::ke(obj.particles[mi])) ? ei : mi;
        else if(ei != kNoMatch)
            li = ei;
        else if(mi != kNoMatch)
            li = mi;
        else
            return PLACEHOLDERVALUE;

        double Mn = 939.565;
        double Mp = 938.272;
        double Ml = (li == ei) ? ELECTRON_MASS : MUON_MASS;
        double EB = PROTON_BINDING_ENERGY;

        double El = pvars::energy(obj.particles[li]);
        double pz = pvars::pz(obj.particles[li]);

        double numerator   = 2*(Mn - EB)*El - ((Mn - EB)*(Mn - EB) + Ml*Ml - Mp*Mp);
        double denominator = 2*((Mn - EB) - El + pz);

        return (numerator / denominator) / 1000.0;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, energy_qel, energy_qel);

    /**
     * @brief Variable for energy reconstruction assuming CCQE kinematics using
     * the proton.
     * @details This function calculates the neutrino energy assuming CCQE
     * kinematics using the leading proton in the interaction. The leading
     * proton is defined as the highest kinetic energy proton in the
     * interaction. If no proton is found, the function returns 
     * PLACEHOLDERVALUE. This does not check that the interaction is actually
     * QE-like.
     * @tparam T the type of interaction (true or reco).
     * @param obj interaction to apply the variable on.
     * @return the reconstructed neutrino energy assuming CCQE kinematics.
     */
    template<class T>
    double energy_qep(const T & obj)
    {
        size_t ei = selectors::leading_electron(obj);
        size_t mi = selectors::leading_muon(obj);
        size_t pi = selectors::leading_proton(obj);
        size_t li = kNoMatch;

        if(ei != kNoMatch && mi != kNoMatch)
            li = (pvars::ke(obj.particles[ei]) > pvars::ke(obj.particles[mi])) ? ei : mi;
        else if(ei != kNoMatch)
            li = ei;
        else if(mi != kNoMatch)
            li = mi;
        else
            return PLACEHOLDERVALUE;

        if(pi == kNoMatch)
            return PLACEHOLDERVALUE;

        double Mn = 939.565;
        double Mp = 938.272;
        double Ml = (li == ei) ? ELECTRON_MASS : MUON_MASS;
        double EB = PROTON_BINDING_ENERGY;

        double Ep = pvars::energy(obj.particles[pi]);
        double pz = pvars::pz(obj.particles[pi]);

        double numerator   = 2*(Mn - EB)*Ep - ((Mn - EB)*(Mn - EB) + Mp*Mp - Ml*Ml);
        double denominator = 2*((Mn - EB) - Ep + pz);

        return (numerator / denominator) / 1000.0;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, energy_qep, energy_qep);

    /**
     * @brief Variable for total visible energy of interaction, including
     * sub-threshold particles.
     * @details This function calculates the total visible energy of the
     * interaction by summing the energy of all particles that are identified
     * as counting towards the final state of the interaction. Sub-threshold
     * particles are included calorimetrically.
     * @tparam T the type of interaction (true or reco).
     * @param obj interaction to apply the variable on.
     * @return the total visible energy of the interaction.
     */
    template<class T>
    double visible_energy_calosub(const T & obj)
    {
        double energy(0);
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                energy += pvars::energy(p);
                if(pvars::pid(p) == pvars::kProton) energy -= PROTON_MASS - PROTON_BINDING_ENERGY;
            }
            else if(pcuts::is_primary(p))
                energy += pvars::calo_ke(p);
        }
        return energy/1000.0;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, visible_energy_calosub, visible_energy_calosub);

    /**
     * @brief Variable for the flash time of the interaction.
     * @details The flash time is the time of the flash observed in the PMTs
     * and associated with the charge deposition in the interaction using the
     * OpT0Finder likelihood method.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the flash time of the interaction.
     */
    template<class T>
    double flash_time(const T & obj)
    {
        if(obj.flash_times.size() > 0)
            return obj.flash_times[0];
        return PLACEHOLDERVALUE;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Reco, flash_time, flash_time);

    /**
     * @brief Variable for the flash score of the interaction.
     * @details The flash score is the likelihood score of the flash observed
     * in the PMTs and associated with the charge deposition in the interaction
     * by the OpT0Finder likelihood method.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the flash score of the interaction.
     */
    template<class T>
    double flash_score(const T & obj)
    {
        if(obj.flash_scores.size() > 0)
            return obj.flash_scores[0];
        return PLACEHOLDERVALUE;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Reco, flash_score, flash_score);

    /**
     * @brief Variable for the flash total photoelectron count of the
     * interaction.
     * @details The flash total photoelectron count is the total number of
     * photoelectrons observed in the PMTs and associated with the charge
     * deposition in the interaction using the OpT0Finder likelihood method.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the flash total photoelectron count of the interaction.
     */
    template<class T>
    double flash_total_pe(const T & obj) { return obj.flash_total_pe; }
    REGISTER_VAR_SCOPE(RegistrationScope::Reco, flash_total_pe, flash_total_pe);

    /**
     * @brief Variable for the flash hypothesis total photoelectron count of
     * the interaction.
     * @details The flash hypothesis total photoelectron count is the total
     * number of photoelectrons predicted by OpT0Finder for the interaction in
     * the flash associated with the charge deposition in the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the flash hypothesis total photoelectron count of the interaction.
     */
    template<class T>
    double flash_hypothesis(const T & obj) { return obj.flash_hypo_pe; }
    REGISTER_VAR_SCOPE(RegistrationScope::Reco, flash_hypothesis, flash_hypothesis);

    /**
     * @brief Variable for the x-coordinate of the interaction vertex.
     * @details The interaction vertex is 3D point in space where the neutrino
     * interacted to produce the primary particles in the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the x-coordinate of the interaction vertex.
     */
    template<class T>
    double vertex_x(const T & obj) { return obj.vertex[0]; }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, vertex_x, vertex_x);

    /**
     * @brief Variable for the y-coordinate of the interaction vertex.
     * @details The interaction vertex is 3D point in space where the neutrino
     * interacted to produce the primary particles in the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the y-coordinate of the interaction vertex.
     */
    template<class T>
    double vertex_y(const T & obj) { return obj.vertex[1]; }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, vertex_y, vertex_y);

    /**
     * @brief Variable for the z-coordinate of the interaction vertex.
     * @details The interaction vertex is 3D point in space where the neutrino
     * interacted to produce the primary particles in the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the z-coordinate of the interaction vertex.
     */
    template<class T>
    double vertex_z(const T & obj) { return obj.vertex[2]; }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, vertex_z, vertex_z);

    /**
     * @brief Variable for the PRISM off-axis angle of the interaction for a
     * location consistent with SBND detector location.
     * @details The PRISM off-axis angle is the angle made by the neutrino
     * direction vector and the vector aligned with the BNB axis (z-axis).
     * Because we have no handle on the production vertex, we assume the
     * direction is the one formed by the unit vector pointing from the BNB
     * target to the interaction vertex.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the PRISM off-axis angle of the interaction.
     */
    template<class T>
    double off_axis_angle_sbnd(const T & obj)
    {
        return 180./3.141592653589793 * std::atan(std::sqrt(
            std::pow(vertex_x(obj) + 74, 2) +
            std::pow(vertex_y(obj), 2)
        ) / 11000);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, off_axis_angle_sbnd, off_axis_angle_sbnd);

    /**
     * @brief Variable for the PRISM off-axis angle of the interaction for a
     * location consistent with ICARUS detector location.
     * @details The PRISM off-axis angle is the angle made by the neutrino
     * direction vector and the vector aligned with the BNB axis (z-axis).
     * Because we have no handle on the production vertex, we assume the
     * direction is the one formed by the unit vector pointing from the BNB
     * target to the interaction vertex. 59105 cm is the distance from the BNB
     * target (600m) minus the offset of the ICARUS origin along the beam axis
     * (8.95m).
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the PRISM off-axis angle of the interaction.
     */
    template<class T>
    double off_axis_angle_icarus(const T & obj)
    {
        return 180./3.141592653589793 * std::atan(std::sqrt(
            std::pow(vertex_x(obj), 2) +
            std::pow(vertex_y(obj), 2)
        ) / (vertex_z(obj) + 59105));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, off_axis_angle_icarus, off_axis_angle_icarus);

    /**
     * @brief Variable for the transverse momentum of the interaction counting
     * only particles identified as contributing to the final state.
     * @details This function calculates the transverse momentum of the
     * interaction by summing the transverse momentum of all particles that are
     * identified as counting towards the final state of the interaction. The
     * neutrino direction is assumed to either be the BNB axis direction
     * (z-axis) or the unit vector pointing from the NuMI target to the
     * interaction vertex. See @ref utilities::transverse_momentum for details
     * on the extraction of the transverse momentum.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the transverse momentum of the primary particles.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double dpT(const T & obj)
    {
        utilities::three_vector pt = {0, 0, 0};
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                // Sum up the transverse momentum of all final state particles
                utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                utilities::three_vector this_pt = utilities::transverse_momentum(momentum, vtx);
                pt = utilities::add(pt, this_pt);
            }
        }
        return utilities::magnitude(pt);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, dpT, dpT);

    /**
     * @brief Variable for the transverse momentum of the interaction counting
     * only the leading charged lepton and proton.
     * @details This function calculates the transverse momentum of the
     * interaction by summing the transverse momentum of the leading charged
     * lepton and proton. The neutrino direction is assumed to either be the
     * BNB axis direction (z-axis) or the unit vector pointing from the NuMI
     * target to the interaction vertex. See @ref utilities::transverse_momentum
     * for details on the extraction of the transverse momentum.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the transverse momentum of the leading charged lepton and proton.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double dpT_lp(const T & obj)
    {
        
        utilities::three_vector l_pt = {0, 0, 0};
        utilities::three_vector p_pt = {0, 0, 0};
        double l_ke(0), p_ke(0);
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                // Find the leading charged lepton and proton
                if((pvars::pid(p) == pvars::kElectron || pvars::pid(p) == pvars::kMuon) && pvars::ke(p) > l_ke)
                {
                    l_ke = pvars::ke(p);
                    utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                    utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                    l_pt = utilities::transverse_momentum(momentum, vtx);
                }
                else if(pvars::pid(p) == pvars::kProton && pvars::ke(p) > p_ke)
                {
                    p_ke = pvars::ke(p);
                    utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                    utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                    p_pt = utilities::transverse_momentum(momentum, vtx);
                }
            }
        }
        if(l_ke == 0 || p_ke == 0)
            return PLACEHOLDERVALUE;
        else
            return utilities::magnitude(utilities::add(l_pt, p_pt));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, dpT_lp, dpT_lp);

    /**
     * @brief Variable for dphi_T of the interaction.
     * @details dphi_T is a transverse kinematic imbalance variable defined
     * using the transverse momentum of the leading muon and the total hadronic
     * system. This variable is sensitive to the presence of F.S.I. The
     * neutrino direction is assumed to either be the BNB axis direction
     * (z-axis) or the unit vector pointing from the NuMI target to the
     * interaction vertex. See @ref utilities::transverse_momentum for details
     * on the extraction of the transverse momentum.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the phi_T of the interaction.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double dphiT(const T & obj)
    {
        utilities::three_vector lepton_pt = {0, 0, 0};
        utilities::three_vector hadronic_pt = {0, 0, 0};
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                // There should only be one lepton, so replace the lepton
                // transverse momentum if the particle is a lepton.
                utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                utilities::three_vector this_pt = utilities::transverse_momentum(momentum, vtx);
                if(pvars::pid(p) == pvars::kElectron || pvars::pid(p) == pvars::kMuon)
                    lepton_pt = this_pt;
                // The total hadronic system is treated as a single object.
                else if(pvars::pid(p) > 2)
                    hadronic_pt = utilities::add(hadronic_pt, this_pt);
            }
        }
        return std::acos(-1 * utilities::dot_product(lepton_pt, hadronic_pt) / (utilities::magnitude(lepton_pt) * utilities::magnitude(hadronic_pt)));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, dphiT, dphiT);

    /**
     * @brief Variable for dalpha_T of the interaction.
     * @details dalpha_T is a transverse kinematic imbalance variable defined
     * using the transverse momentum of the total hadronic system and the
     * outgoing lepton. The neutrino direction is assumed to either be the BNB
     * axis direction (z-axis) or the unit vector pointing from the NuMI target
     * to the interaction vertex. See @ref utilities::transverse_momentum for
     * details on the extraction of the transverse momentum.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the alpha_T of the interaction.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double dalphaT(const T & obj)
    {
        utilities::three_vector lepton_pt = {0, 0, 0};
        utilities::three_vector total_pt = {0, 0, 0};
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                // There should only be one lepton, so replace the lepton
                // transverse momentum if the particle is a lepton.
                utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                utilities::three_vector this_pt = utilities::transverse_momentum(momentum, vtx);
                if(pvars::pid(p) == pvars::kElectron || pvars::pid(p) == pvars::kMuon)
                    lepton_pt = this_pt;
                total_pt = utilities::add(total_pt, this_pt);
            }
        }
        return std::acos(-1 * utilities::dot_product(total_pt, lepton_pt) / (utilities::magnitude(total_pt) * utilities::magnitude(lepton_pt)));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, dalphaT, dalphaT);

    /**
     * @brief Variable for the missing longitudinal momentum of the
     * interaction.
     * @details The missing longitudinal momentum is calculated as the
     * difference between the total longitudinal momentum of the final state
     * particles and the best estimate of the neutrino energy. The neutrino
     * energy is calculated using @ref vars::visible_energy.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the missing longitudinal momentum of the interaction.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double dpL(const T & obj)
    {
        utilities::three_vector lepton_pl = {0, 0, 0};
        utilities::three_vector hadronic_pl = {0, 0, 0};
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                // There should only be one lepton, so replace the lepton
                // transverse momentum if the particle is a lepton.
                utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                utilities::three_vector this_pl = utilities::longitudinal_momentum(momentum, vtx);
                if(pvars::pid(p) == pvars::kElectron || pvars::pid(p) == pvars::kMuon)
                    lepton_pl = this_pl;
                // The total hadronic system is treated as a single object.
                else if(pvars::pid(p) > 2)
                    hadronic_pl = utilities::add(hadronic_pl, this_pl);
            }
        }
        return utilities::magnitude(utilities::add(hadronic_pl, lepton_pl)) - 1000*vars::visible_energy(obj);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, dpL, dpL);

    /**
     * @brief Variable for the missing longitudinal momentum of the interaction
     * counting only the leading charged lepton and proton.
     * @details The missing longitudinal momentum is calculated as the
     * difference between the total longitudinal momentum of the leading charged
     * lepton and proton and the best estimate of the neutrino energy. The
     * neutrino energy is calculated using @ref vars::visible_energy.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the missing longitudinal momentum of the leading charged lepton
     * and proton.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double dpL_lp(const T & obj)
    {
        utilities::three_vector l_pl = {0, 0, 0};
        utilities::three_vector p_pl = {0, 0, 0};
        double l_ke(0), p_ke(0);
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                // Find the leading charged lepton and proton
                if((pvars::pid(p) == pvars::kElectron || pvars::pid(p) == pvars::kMuon) && pvars::ke(p) > l_ke)
                {
                    l_ke = pvars::ke(p);
                    utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                    utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                    l_pl = utilities::longitudinal_momentum(momentum, vtx);
                }
                else if(pvars::pid(p) == pvars::kProton && pvars::ke(p) > p_ke)
                {
                    p_ke = pvars::ke(p);
                    utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                    utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                    p_pl = utilities::longitudinal_momentum(momentum, vtx);
                }
            }
        }
        if(l_ke == 0 || p_ke == 0)
            return PLACEHOLDERVALUE;
        else
            return utilities::magnitude(utilities::add(l_pl, p_pl)) - 1000*vars::visible_energy(obj);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, dpL_lp, dpL_lp);

    /**
     * @brief Variable for the estimate of the momentum of the struck nucleon.
     * @details The estimate of the momentum of the struck nucleon is calculated
     * as the quadrature sum of the transverse momentum (see @ref vars::dpT) and
     * the missing longitudinal momentum (see @ref vars::dpL).
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the estimate of the momentum of the struck nucleon.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double pn(const T & obj) { return std::sqrt(std::pow(vars::dpT(obj), 2) + std::pow(vars::dpL(obj), 2)); }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, pn, pn);

    /**
     * @brief Variable for the estimate of the momentum of the struck nucleon
     * counting only the leading charged lepton and proton.
     * @details The estimate of the momentum of the struck nucleon is calculated
     * as the quadrature sum of the transverse momentum (see @ref vars::dpT_lp)
     * and the missing longitudinal momentum (see @ref vars::dpL_lp).
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the estimate of the momentum of the struck nucleon.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double pn_lp(const T & obj) { return std::sqrt(std::pow(vars::dpT_lp(obj), 2) + std::pow(vars::dpL_lp(obj), 2)); }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, pn_lp, pn_lp);

    /**
     * @brief Variable for the opening angle between leading muon and proton.
     * @details The leading muon and proton are defined as the particles with the
     * highest kinetic energy. The opening angle is defined as the arccosine of
     * the dot product of the momentum vectors of the leading muon and proton.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the opening angle between the leading muon and
     * proton.
     */
    template<class T>
    double opening_angle(const T & obj)
    {
        size_t mi = selectors::leading_muon(obj);
        size_t pi = selectors::leading_proton(obj);
        if(mi == kNoMatch || pi == kNoMatch)
            return kNoMatchValue; // No leading muon or proton found.
        else
        {
            auto & m(obj.particles[mi]);
            auto & p(obj.particles[pi]);
            return std::acos(m.start_dir[0] * p.start_dir[0] + m.start_dir[1] * p.start_dir[1] + m.start_dir[2] * p.start_dir[2]);
        }
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, opening_angle, opening_angle);

    template<class T>
    double photon_opening_angle(const T & obj)
    {
        size_t p1 = selectors::leading_photon(obj);
        size_t p2 = selectors::secondary_photon(obj);
        if(p1 == kNoMatch || p2 == kNoMatch)
            return kNoMatchValue; // No leading muon or proton found.
        else
        {
            auto & m(obj.particles[p1]);
            auto & p(obj.particles[p2]);
            return std::acos(m.start_dir[0] * p.start_dir[0] + m.start_dir[1] * p.start_dir[1] + m.start_dir[2] * p.start_dir[2]);
        }
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, photon_opening_angle, photon_opening_angle);

    /**
     * @brief Variable for the (primary) photon multiplicity of the
     * interaction.
     * @details This function calculates the multiplicity of primary
     * photons in the interaction by counting the number of primary particles
     * that are identified as photons and have a kinetic energy above a
     * threshold. The threshold is set by the `params` vector, which defaults
     * to 25 MeV. The function returns the number of primary photons in the
     * interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a photon to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return the multiplicity of primary photons in the interaction.
     */
    template<class T>
    double photon_multiplicity(const T & obj, std::vector<double> params={25.0,})
    {
        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) == pvars::kPhoton && pvars::primary_classification(p) && pvars::ke(p) >= params[0])
                ++count;
        }
        return count;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, photon_multiplicity, photon_multiplicity);

    /**
     * @brief Variable for the (primary) electron multiplicity of the
     * interaction.
     * @details This function calculates the multiplicity of primary electrons
     * in the interaction by counting the number of primary particles that are
     * identified as electrons and have a kinetic energy above a threshold. The
     * threshold is set by the `params` vector, which defaults to 25 MeV. The
     * function returns the number of primary electrons in the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for an electron to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return the multiplicity of primary electrons in the interaction.
     */
    template<class T>
    double electron_multiplicity(const T & obj, std::vector<double> params={25.0,})
    {
        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) == pvars::kElectron && pvars::primary_classification(p) && pvars::ke(p) >= params[0])
                ++count;
        }
        return count;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, electron_multiplicity, electron_multiplicity);

    /**
     * @brief Variable for the non-primary shower multiplicity of the
     * interaction.
     * @details This function calculates the multiplicity of non-primary
     * showers in the interaction by counting the number of non-primary particles
     * that are identified as photons or electrons and have a kinetic energy above a
     * threshold. The threshold is set by the `params` vector, which defaults
     * to 25 MeV. The function returns the number of non-primary showers in the
     * interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a shower to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return the multiplicity of non-primary showers in the interaction.
     */
    template<class T>
    double nonprimary_shower_multiplicity(const T & obj, std::vector<double> params={25.0,})
    {
        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) <= 1 && !pvars::primary_classification(p) && pvars::ke(p) >= params[0])
                ++count;
        }
        return count;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, nonprimary_shower_multiplicity, nonprimary_shower_multiplicity);

    /**
     * @brief Variable for the (primary) muon multiplicity of the
     * interaction.
     * @details This function calculates the multiplicity of primary muons in
     * the interaction by counting the number of primary particles that are
     * identified as muons and have a kinetic energy above a threshold. The
     * threshold is set by the `params` vector, which defaults to 25 MeV. The
     * function returns the number of primary muons in the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a muon to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return the multiplicity of primary muons in the interaction.
     */
    template<class T>
    double muon_multiplicity(const T & obj, std::vector<double> params={25.0,})
    {
        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) == pvars::kMuon && pvars::primary_classification(p) && pvars::ke(p) >= params[0])
                ++count;
        }
        return count;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, muon_multiplicity, muon_multiplicity);

    /**
     * @brief Variable for the (primary) pion multiplicity of the
     * interaction.
     * @details This function calculates the multiplicity of primary pions in
     * the interaction by counting the number of primary particles that are
     * identified as pions and have a kinetic energy above a threshold. The
     * threshold is set by the `params` vector, which defaults to 25 MeV. The
     * function returns the number of primary pions in the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a pion to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return the multiplicity of primary pions in the interaction.
     */
    template<class T>
    double pion_multiplicity(const T & obj, std::vector<double> params={25.0,})
    {
        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) == pvars::kPion && pvars::primary_classification(p) && pvars::ke(p) >= params[0])
                ++count;
        }
        return count;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, pion_multiplicity, pion_multiplicity);

    /**
     * @brief Variable for the (primary) proton multiplicity of the
     * interaction.
     * @details This function calculates the multiplicity of primary protons in
     * the interaction by counting the number of primary particles that are
     * identified as protons and have a kinetic energy above a threshold. The
     * threshold is set by the `params` vector, which defaults to 25 MeV. The
     * function returns the number of primary protons in the interaction.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @param params the parameters for the cut. In this case, this sets the
     * kinetic energy threshold for a proton to count towards the
     * multiplicity. Defaults to 25 MeV.
     * @return the multiplicity of primary protons in the interaction.
     */
    template<class T>
    double proton_multiplicity(const T & obj, std::vector<double> params={25.0,})
    {
        size_t count(0);
        for(const auto & p : obj.particles)
        {
            if(pvars::pid(p) == pvars::kProton && pvars::primary_classification(p) && pvars::ke(p) >= params[0])
                ++count;
        }
        return count;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, proton_multiplicity, proton_multiplicity);

    /**
     * @brief Variable for the distance between the interaction vertex and the
     * leading muon start point.
     * @details This function calculates the distance from the leading muon
     * start point to the interaction vertex. The leading muon is defined as
     * the particle with the highest kinetic energy that is identified as a
     * muon. If no leading muon is found, the function returns the usual 
     * PLACEHOLDERVALUE.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the distance from the leading muon start point to the
     * interaction vertex.
     */
    template<class T>
    double leading_muon_vertex_gap(const T & obj)
    {
        // Find the leading muon in the interaction.
        size_t mi = selectors::leading_muon(obj);
        if(mi == kNoMatch) return PLACEHOLDERVALUE;
        auto & m(obj.particles[mi]);
        
        // Calculate the distance from the leading muon start point to the
        // interaction vertex.
        utilities::three_vector vtx = {obj.vertex[0], obj.vertex[1], obj.vertex[2]};
        utilities::three_vector muon_start = {pvars::start_x(m), pvars::start_y(m), pvars::start_z(m)};
        return utilities::magnitude(utilities::subtract(muon_start, vtx));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, leading_muon_vertex_gap, leading_muon_vertex_gap);

    template<class T>
    double vertex_distance(const T & obj, std::vector<double> params={0.0,})
    {   
        size_t i = selectors::leading_electron(obj);
        if (i == kNoMatch) return false;
        const auto & p = obj.particles[i];
        return p.vertex_distance >= 0 ? (double)p.vertex_distance : PLACEHOLDERVALUE;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Reco, vertex_distance, vertex_distance);


    template<class T>
    double reco_interaction_type(const T & obj)
    {
        int nEle(0);
        int nMu(0);
        int nPi(0);
        int nProton(0);
        for (size_t i = 0; i < obj.particles.size(); ++i)
        {
            if(pvars::pid(obj.particles[i]) == pvars::kElectron && pvars::primary_classification(obj.particles[i]))
                nEle++;
            else if(pvars::pid(obj.particles[i]) == pvars::kMuon && pvars::primary_classification(obj.particles[i]))
                nMu++;
            else if(pvars::pid(obj.particles[i]) == pvars::kPion && pvars::primary_classification(obj.particles[i]))
                nPi++;
            else if(pvars::pid(obj.particles[i]) == pvars::kProton && pvars::primary_classification(obj.particles[i]))
                nProton++;
        }

        if(nEle > 0 && nMu == 0 && nPi == 0 && nProton == 1)
            return 1; // CC QE-like
        else if(nEle > 0 && nMu == 0 && nPi == 0 && nProton == 2)
            return 2; // CC MEC-like
        else if(nEle > 0 && nMu == 0 && nPi == 0 && nProton > 2)
            return 3; // CC DIS-like
        else if(nEle > 0 && nMu == 0 && nPi == 1)
            return 4; // RES-like
        else if(nEle > 0 && nMu == 0)
            return 5; // Other nuE
        else
            return 0; // Other interaction type
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Reco, reco_interaction_type, reco_interaction_type);

    template<class T>
    double momentum_transfer(const T & obj)
    {
        return obj.momentum_transfer;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::True, momentum_transfer, momentum_transfer);

    template<class T>
    double hadronic_invariant_mass(const T & obj)
    {
        return obj.hadronic_invariant_mass;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::True, hadronic_invariant_mass, hadronic_invariant_mass);

    template<class T>
    double is_nu(const T & obj)
    {
        return -5.0; // Default value for non-neutrino interactions.
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, is_nu, is_nu);

    template<class T>
    double is_data(const T & obj)
    {
        return g_isdata ? 1.0 : 0.0;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, is_data, is_data);

    /**
     * @brief Variable indicating whether the tree is a signal tree.
     * @details Returns 1.0 if the tree was marked issignal = true in the TOML,
     * 0.0 otherwise. Set via the global g_issignal before each tree is processed.
     * @tparam T the type of interaction (reco).
     * @param obj the interaction to apply the variable on.
     * @return 1.0 if signal tree, 0.0 otherwise.
     */
    template<class T>
    double cut_type(const T & obj)
    {
        return g_issignal ? 1.0 : 0.0;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, cut_type, cut_type);


    template<class T>
    double true_pdg_from_reco(const T & obj, std::vector<double> params={}){
        // This variable is intended for MatchedInteraction only. When used with
        // MatchedInteraction we look up the leading electron in the reco
        // interaction and follow its particle->match_ids to the true particle.
        if constexpr(std::is_same_v<T, MatchedInteraction>) {


            size_t i = utilities::leading_particle_type(obj.reco, static_cast<int>(params[0]));
            if (i == kNoMatch) return kNoMatchValue;
            if (!(obj.truth)) return kNoMatchValue;

            const auto & reco_particle = obj.reco.particles[i];
            if (reco_particle.match_ids.empty()) return kNoMatchValue;

            // Particle match_ids are identifiers (ids), not indices into the
            // truth particle vector. Find the truth particle whose `.id`
            // matches the reported match id.

            //std::cout << "looking for match id " << reco_particle.match_ids[0] << " among truth particles..." << std::endl;
            auto target_id = reco_particle.match_ids[0];
            for (const auto & tp : obj.truth->particles) {
                //std::cout << "\t" << "truth particle id: " << tp.id << ", pdg_code: " << tp.pdg_code << std::endl;
                if (tp.id == target_id) {
                    //std::cout << "\t\tfound match! pdg code: " << tp.pdg_code << std::endl;
                    return static_cast<double>(tp.pdg_code);
                }
            }
            // No matching truth particle found for this id.
            return kNoMatchValue;
        }
        // Not supported for non-matched interaction types; return NaN marker.
        return kNoMatchValue;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Matched, true_pdg_from_reco, true_pdg_from_reco);

    template<class T>
    double ele_beam_open_angle(const T & obj)
    {
        size_t i = selectors::leading_electron(obj);
        if (i == kNoMatch) return PLACEHOLDERVALUE;
        const auto & p = obj.particles[i];

        utilities::three_vector p_dir = {pvars::px(p), pvars::py(p), pvars::pz(p)};
        utilities::three_vector vtx = {obj.vertex[0], obj.vertex[1], obj.vertex[2]};

        p_dir = utilities::normalize(p_dir);
        utilities::three_vector unit;
        if constexpr(!BEAM_IS_NUMI)
            unit = std::make_tuple(0, 0, 1);
        else
        {
            utilities::three_vector beam = std::make_tuple(315.120380 + std::get<0>(vtx), 33.644912 + std::get<1>(vtx), 733.632532 + std::get<2>(vtx));
            unit = utilities::normalize(beam);
        }
        double open_angle = std::get<0>(p_dir) * std::get<0>(unit) + std::get<1>(p_dir) * std::get<1>(unit) + std::get<2>(p_dir) * std::get<2>(unit);
        return open_angle;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, ele_beam_open_angle, ele_beam_open_angle);

    /**
     * @brief Four-momentum transfer Q^2 (GeV^2) from the leading electron.
     * @details Q^2 = 2 E_nu (E_e - p_e cos(theta)) - m_e^2, with E_nu the
     * visible energy (@ref visible_energy), E_e and p_e the leading electron's
     * total energy and momentum, and theta its angle to the beam
     * (@ref ele_beam_open_angle, which is already a cosine).
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return Q^2 in GeV^2, or NaN if there is no leading electron.
     */
    template<class T>
    double electron_q2(const T & obj)
    {
        size_t i = selectors::leading_electron(obj);
        if (i == kNoMatch) return kNoMatchValue;
        const auto & p = obj.particles[i];
        double enu = visible_energy(obj);
        double ee = pvars::energy(p) / 1000.0;
        double me = pvars::mass(p) / 1000.0;
        double pe = std::sqrt(std::max(ee * ee - me * me, 0.0));
        double cos_theta = ele_beam_open_angle(obj);
        if(!std::isfinite(enu) || !std::isfinite(ee) || !std::isfinite(cos_theta)) return kNoMatchValue;
        return 2.0 * enu * (ee - pe * cos_theta) - me * me;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, electron_q2, electron_q2);

    /**
     * @brief Hadronic invariant mass W (GeV) from the leading electron.
     * @details W^2 = M_N^2 + 2 M_N (E_nu - E_e) - Q^2, with M_N the average
     * nucleon mass, E_nu the visible energy and Q^2 from @ref electron_q2.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return W in GeV, or NaN if there is no leading electron or W^2 < 0.
     */
    template<class T>
    double electron_w(const T & obj)
    {
        constexpr double kNucleonMass = 0.93892; // GeV, average of p and n
        double q2 = electron_q2(obj);
        if(!std::isfinite(q2)) return kNoMatchValue;
        size_t i = selectors::leading_electron(obj);
        double ee = pvars::energy(obj.particles[i]) / 1000.0;
        double w2 = kNucleonMass * kNucleonMass + 2.0 * kNucleonMass * (visible_energy(obj) - ee) - q2;
        if(!(w2 >= 0)) return kNoMatchValue;
        return std::sqrt(w2);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, electron_w, electron_w);

    /**
     * @brief Invariant mass W (GeV) of the visible hadronic final state.
     * @details Sums the four-momenta (total energy and momentum) of all
     * final-state particles (@ref pcuts::final_state_signal) other than
     * electrons and muons (protons with their full energy, mass included).
     * Defined without a lepton, so it also works in the
     * NC/photon sidebands. Invisible particles (neutrons) are missed.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return W in GeV, or NaN if there are no such particles.
     */
    template<class T>
    double hadronic_w(const T & obj)
    {
        double e(0), px(0), py(0), pz(0);
        size_t n(0);
        for(const auto & p : obj.particles)
        {
            if(!pcuts::final_state_signal(p)) continue;
            if(pvars::pid(p) == pvars::kElectron || pvars::pid(p) == pvars::kMuon) continue;
            // Momentum magnitude from medulla's own energy (pvars::energy, which
            // applies the KE method and shower scale), direction from SPINE's
            // momentum vector, so E and p are consistent.
            double pe = pvars::energy(p), m = pvars::mass(p);
            double dx = pvars::px(p), dy = pvars::py(p), dz = pvars::pz(p);
            double dn = std::sqrt(dx * dx + dy * dy + dz * dz);
            if(!std::isfinite(pe) || !std::isfinite(dn) || dn <= 0) continue;
            double pmag = std::sqrt(std::max(pe * pe - m * m, 0.0));
            e += pe; px += pmag * dx / dn; py += pmag * dy / dn; pz += pmag * dz / dn;
            ++n;
        }
        if(n == 0) return kNoMatchValue;
        double m2 = e * e - (px * px + py * py + pz * pz);
        if(!(m2 >= 0)) return kNoMatchValue;
        return std::sqrt(m2) / 1000.0;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, hadronic_w, hadronic_w);
    
    template<class T>
    double pi0_invariant_mass(const T & obj)
    {
        double invariant_mass = utilities::get_pi0_invariant_mass(obj);
        return invariant_mass; 
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, pi0_invariant_mass, pi0_invariant_mass);

}
#endif // VARIABLES_H
