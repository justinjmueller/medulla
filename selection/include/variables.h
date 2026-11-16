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
#define NUCLEON_MASS 938.9187473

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
     * @brief Variable for the difference between the CCQE-kinematics and
     * visible energies of the interaction normalized by the visible energy.
     * @details This variable exists to be used for studies of the performance
     * (and systematic coverage) of the energy reconstruction without needing to
     * save sensitive quantities, in the same manner as
     * pvars::mcs_csda_diff and pvars::calo_csda_diff do at particle level. It
     * is calculated as the CCQE-kinematics energy minus the visible energy,
     * normalized by the visible energy, so it is expected to be near zero for a
     * well-behaved, genuinely QE-like interaction. Both inputs are in GeV, so
     * the ratio is dimensionless.
     *
     * The value is PLACEHOLDERVALUE (NaN) when the interaction has no lepton
     * (energy_qel is then itself PLACEHOLDERVALUE, which propagates) or no
     * visible energy, rather than a division by zero.
     * @tparam T the type of interaction (true or reco).
     * @param obj interaction to apply the variable on.
     * @return the difference between the CCQE-kinematics and visible energies
     * normalized by the visible energy.
     */
    template<class T>
    double qel_visible_diff(const T & obj)
    {
        double visible = visible_energy(obj);
        if(!(visible > 0)) return PLACEHOLDERVALUE;
        return (energy_qel(obj) - visible) / visible;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, qel_visible_diff, qel_visible_diff);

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
                energy += p.calo_ke;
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
     * @brief Variable for dalpha_3D of the interaction.
     * @details dalpha_3D is a generalized kinematic imbalance (GKI) variable
     * defined as the 3D angle between the momentum transfer vector q and the
     * missing momentum (struck nucleon momentum) vector pn. The neutrino
     * energy is calculated using @ref vars::visible_energy, and the neutrino
     * direction is assumed to either be the BNB axis direction (z-axis) or the
     * unit vector pointing from the NuMI target to the interaction vertex.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the dalpha_3D of the interaction in radians.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double dalpha_3D(const T & obj)
    {
        utilities::three_vector lepton_pt = {0, 0, 0};
        utilities::three_vector lepton_pl = {0, 0, 0};
        utilities::three_vector total_pt = {0, 0, 0};
        utilities::three_vector total_pl = {0, 0, 0};
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                // There should only be one lepton, so replace the lepton
                // momentum components if the particle is a lepton.
                utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                utilities::three_vector this_pt = utilities::transverse_momentum(momentum, vtx);
                utilities::three_vector this_pl = utilities::longitudinal_momentum(momentum, vtx);
                if(pvars::pid(p) == pvars::kElectron || pvars::pid(p) == pvars::kMuon)
                {
                    lepton_pt = this_pt;
                    lepton_pl = this_pl;
                }
                total_pt = utilities::add(total_pt, this_pt);
                total_pl = utilities::add(total_pl, this_pl);
            }
        }
        double enu = 1000.0 * vars::visible_energy(obj);
        double q_l = enu - utilities::magnitude(lepton_pl);
        double dp_l = utilities::magnitude(total_pl) - enu;

        double q_mag = std::sqrt(std::pow(utilities::magnitude(lepton_pt), 2) + std::pow(q_l, 2));
        double pn_mag = std::sqrt(std::pow(utilities::magnitude(total_pt), 2) + std::pow(dp_l, 2));
        if(q_mag == 0 || pn_mag == 0)
            return PLACEHOLDERVALUE;

        double q_dot_pn = -1 * utilities::dot_product(total_pt, lepton_pt) + q_l * dp_l;
        return std::acos(q_dot_pn / (q_mag * pn_mag));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, dalpha_3D, dalpha_3D);

    /**
     * @brief Variable for dalpha_3D of the interaction counting only the
     * leading charged lepton and proton.
     * @details This function calculates the 3D angle between the momentum
     * transfer vector q and the missing momentum vector pn using only the
     * leading charged lepton and leading proton. The neutrino energy is
     * calculated using @ref vars::visible_energy.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the dalpha_3D of the leading charged lepton and proton in radians.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double dalpha_3D_lp(const T & obj)
    {
        utilities::three_vector l_pt = {0, 0, 0};
        utilities::three_vector p_pt = {0, 0, 0};
        utilities::three_vector l_pl = {0, 0, 0};
        utilities::three_vector p_pl = {0, 0, 0};
        double l_ke(0), p_ke(0);
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                if((pvars::pid(p) == pvars::kElectron || pvars::pid(p) == pvars::kMuon) && pvars::ke(p) > l_ke)
                {
                    l_ke = pvars::ke(p);
                    utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                    utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                    l_pt = utilities::transverse_momentum(momentum, vtx);
                    l_pl = utilities::longitudinal_momentum(momentum, vtx);
                }
                else if(pvars::pid(p) == pvars::kProton && pvars::ke(p) > p_ke)
                {
                    p_ke = pvars::ke(p);
                    utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                    utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                    p_pt = utilities::transverse_momentum(momentum, vtx);
                    p_pl = utilities::longitudinal_momentum(momentum, vtx);
                }
            }
        }
        if(l_ke == 0 || p_ke == 0)
            return PLACEHOLDERVALUE;

        utilities::three_vector total_pt = utilities::add(l_pt, p_pt);
        utilities::three_vector total_pl = utilities::add(l_pl, p_pl);

        double enu = 1000.0 * vars::visible_energy(obj);
        double q_l = enu - utilities::magnitude(l_pl);
        double dp_l = utilities::magnitude(total_pl) - enu;

        double q_mag = std::sqrt(std::pow(utilities::magnitude(l_pt), 2) + std::pow(q_l, 2));
        double pn_mag = std::sqrt(std::pow(utilities::magnitude(total_pt), 2) + std::pow(dp_l, 2));
        if(q_mag == 0 || pn_mag == 0)
            return PLACEHOLDERVALUE;

        double q_dot_pn = -1 * utilities::dot_product(total_pt, l_pt) + q_l * dp_l;
        return std::acos(q_dot_pn / (q_mag * pn_mag));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, dalpha_3D_lp, dalpha_3D_lp);

    /**
     * @brief Variable for dphi_3D of the interaction.
     * @details dphi_3D is a generalized kinematic imbalance (GKI) variable
     * defined as the 3D opening angle between the momentum transfer vector q
     * and the total hadronic momentum vector. The neutrino energy is
     * calculated using @ref vars::visible_energy, and the neutrino direction
     * is assumed to either be the BNB axis direction (z-axis) or the unit
     * vector pointing from the NuMI target to the interaction vertex.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the dphi_3D of the interaction in radians.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double dphi_3D(const T & obj)
    {
        utilities::three_vector lepton_pt = {0, 0, 0};
        utilities::three_vector lepton_pl = {0, 0, 0};
        utilities::three_vector hadronic_pt = {0, 0, 0};
        utilities::three_vector hadronic_pl = {0, 0, 0};
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                // There should only be one lepton, so replace the lepton
                // momentum components if the particle is a lepton.
                utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                utilities::three_vector this_pt = utilities::transverse_momentum(momentum, vtx);
                utilities::three_vector this_pl = utilities::longitudinal_momentum(momentum, vtx);
                if(pvars::pid(p) == pvars::kElectron || pvars::pid(p) == pvars::kMuon)
                {
                    lepton_pt = this_pt;
                    lepton_pl = this_pl;
                }
                // Use `else` to include pi0 decay photons (kPhoton = 0) in the
                // hadronic system, or `else if(pvars::pid(p) > 2)` to match dphiT/dpL.
                else
                {
                    hadronic_pt = utilities::add(hadronic_pt, this_pt);
                    hadronic_pl = utilities::add(hadronic_pl, this_pl);
                }
            }
        }
        double enu = 1000.0 * vars::visible_energy(obj);
        double q_l = enu - utilities::magnitude(lepton_pl);
        double h_l = utilities::magnitude(hadronic_pl);

        double q_mag = std::sqrt(std::pow(utilities::magnitude(lepton_pt), 2) + std::pow(q_l, 2));
        double h_mag = std::sqrt(std::pow(utilities::magnitude(hadronic_pt), 2) + std::pow(h_l, 2));
        if(q_mag == 0 || h_mag == 0)
            return PLACEHOLDERVALUE;

        double q_dot_h = -1 * utilities::dot_product(lepton_pt, hadronic_pt) + q_l * h_l;
        return std::acos(q_dot_h / (q_mag * h_mag));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, dphi_3D, dphi_3D);

    /**
     * @brief Variable for dphi_3D of the interaction counting only the
     * leading charged lepton and proton.
     * @details This function calculates the 3D opening angle between the
     * momentum transfer vector q and the leading proton momentum vector.
     * The neutrino energy is calculated using @ref vars::visible_energy.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return the dphi_3D of the leading charged lepton and proton in radians.
     * @note The switch to the NuMI beam direction instead of the BNB axis is
     * applied by the definition of a preprocessor macro (BEAM_IS_NUMI).
     */
    template<class T>
    double dphi_3D_lp(const T & obj)
    {
        utilities::three_vector l_pt = {0, 0, 0};
        utilities::three_vector p_pt = {0, 0, 0};
        utilities::three_vector l_pl = {0, 0, 0};
        utilities::three_vector p_pl = {0, 0, 0};
        double l_ke(0), p_ke(0);
        for(const auto & p : obj.particles)
        {
            if(pcuts::final_state_signal(p))
            {
                if((pvars::pid(p) == pvars::kElectron || pvars::pid(p) == pvars::kMuon) && pvars::ke(p) > l_ke)
                {
                    l_ke = pvars::ke(p);
                    utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                    utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                    l_pt = utilities::transverse_momentum(momentum, vtx);
                    l_pl = utilities::longitudinal_momentum(momentum, vtx);
                }
                else if(pvars::pid(p) == pvars::kProton && pvars::ke(p) > p_ke)
                {
                    p_ke = pvars::ke(p);
                    utilities::three_vector momentum = {pvars::px(p), pvars::py(p), pvars::pz(p)};
                    utilities::three_vector vtx = {pvars::start_x(p), pvars::start_y(p), pvars::start_z(p)};
                    p_pt = utilities::transverse_momentum(momentum, vtx);
                    p_pl = utilities::longitudinal_momentum(momentum, vtx);
                }
            }
        }
        if(l_ke == 0 || p_ke == 0)
            return PLACEHOLDERVALUE;

        double enu = 1000.0 * vars::visible_energy(obj);
        double q_l = enu - utilities::magnitude(l_pl);
        double p_l = utilities::magnitude(p_pl);

        double q_mag = std::sqrt(std::pow(utilities::magnitude(l_pt), 2) + std::pow(q_l, 2));
        double p_mag = std::sqrt(std::pow(utilities::magnitude(p_pt), 2) + std::pow(p_l, 2));
        if(q_mag == 0 || p_mag == 0)
            return PLACEHOLDERVALUE;

        double q_dot_p = -1 * utilities::dot_product(l_pt, p_pt) + q_l * p_l;
        return std::acos(q_dot_p / (q_mag * p_mag));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, dphi_3D_lp, dphi_3D_lp);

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

    /**
     * @brief Four-momentum transfer squared Q² in GeV².
     * @details Q² = 2·Eν·(Eμ − pμ·cosθbeam) − mμ², where Eν is the visible
     * energy, Eμ and pμ are the leading primary muon energy and momentum
     * magnitude, and cosθbeam is computed from the momentum components.
     * All quantities in GeV. Requires leading_primary_muon from stage 1.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return Q² in GeV², or PLACEHOLDERVALUE if no primary muon is found.
     */
    template<class T>
    double Q2(const T & obj)
    {
        size_t mi = selectors::leading_primary_muon(obj);
        if(mi == kNoMatch) return PLACEHOLDERVALUE;
        const auto & m(obj.particles[mi]);
        double pmod = std::sqrt(pvars::px(m)*pvars::px(m) + pvars::py(m)*pvars::py(m) + pvars::pz(m)*pvars::pz(m));
        double beam_costheta = pvars::pz(m) / pmod;
        return 2*visible_energy(obj)*((pvars::energy(m)/1000.0) - pvars::p(m)*beam_costheta)
               - std::pow(MUON_MASS/1000.0, 2);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, Q2, Q2);

    /**
     * @brief Hadronic invariant mass W in GeV.
     * @details W = sqrt(mN² + 2·mN·(Eν − Eμ) − Q²), where Eν is the visible
     * energy and Eμ is the leading primary muon energy. Requires
     * leading_primary_muon from stage 1.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return W in GeV, or PLACEHOLDERVALUE if no primary muon is found.
     */
    template<class T>
    double W(const T & obj)
    {
        size_t mi = selectors::leading_primary_muon(obj);
        if(mi == kNoMatch) return PLACEHOLDERVALUE;
        const auto & m(obj.particles[mi]);
        double mN = NUCLEON_MASS / 1000.0;
        return std::sqrt(mN*mN + 2*mN*(visible_energy(obj) - pvars::energy(m)/1000.0) - Q2(obj));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, W, W);

    /**
     * @brief Hadronic invariant mass W using calorimetric-substituted visible energy.
     * @details Same as W but uses visible_energy_calosub for Eν. Requires
     * leading_primary_muon from stage 1.
     * @tparam T the type of interaction (true or reco).
     * @param obj the interaction to apply the variable on.
     * @return W in GeV, or PLACEHOLDERVALUE if no primary muon is found.
     */
    template<class T>
    double W_calosub(const T & obj)
    {
        size_t mi = selectors::leading_primary_muon(obj);
        if(mi == kNoMatch) return PLACEHOLDERVALUE;
        const auto & m(obj.particles[mi]);
        double mN = NUCLEON_MASS / 1000.0;
        return std::sqrt(mN*mN + 2*mN*(visible_energy_calosub(obj) - pvars::energy(m)/1000.0) - Q2(obj));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, W_calosub, W_calosub);
}
#endif // VARIABLES_H
