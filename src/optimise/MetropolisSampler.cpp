#include <MetropolisSampler.h>
#include <Rand.h>
#include <stdexcept>
#include <cmath>

const ParameterDict &
MetropolisSampler::GetSigmas() const
{
    return fSigmas;
}

void MetropolisSampler::SetSigmas(const ParameterDict &sig_)
{
    fSigmas = sig_;
}

void MetropolisSampler::Fix(const std::string &name_)
{
    if (fReflections.count(name_))
        throw std::invalid_argument("Cannot fix parameter '" + name_ + "' while its reflection is active");
    fFixedParameters.insert(name_);
}

void MetropolisSampler::Release(const std::string &name_)
{
    fFixedParameters.erase(name_);
}

void MetropolisSampler::SetReflection(const std::string &name_, double centre_, double probability_)
{
    if (!std::isfinite(probability_) || probability_ < 0 || probability_ > 1)
        throw std::invalid_argument("Reflection probability must be finite and between zero and one");
    if (!std::isfinite(centre_))
        throw std::invalid_argument("Reflection centre must be finite");
    if (probability_ > 0 && fFixedParameters.count(name_))
        throw std::invalid_argument("Cannot reflect fixed parameter '" + name_ + "'");
    double total = probability_;
    for (std::map<std::string, ReflectionProposal>::const_iterator reflection = fReflections.begin();
         reflection != fReflections.end(); ++reflection)
        if (reflection->first != name_)
            total += reflection->second.probability;
    if (total > 1)
        throw std::invalid_argument("Reflection probabilities must sum to at most one");
    if (probability_ == 0)
        fReflections.erase(name_);
    else
        fReflections[name_] = {centre_, probability_};
}

ParameterDict
MetropolisSampler::Draw(const ParameterDict &current_)
{
    if (!fReflections.empty())
    {
        // Validate every active reflection before drawing, even if it is unlikely to be selected.
        for (std::map<std::string, ReflectionProposal>::const_iterator reflection = fReflections.begin();
             reflection != fReflections.end(); ++reflection)
            if (!current_.count(reflection->first))
                throw std::invalid_argument("Reflection parameter '" + reflection->first +
                                            "' is absent from the current parameter dictionary");

        double draw = Rand::Uniform();
        for (std::map<std::string, ReflectionProposal>::const_iterator reflection = fReflections.begin();
             reflection != fReflections.end(); ++reflection)
        {
            if (draw < reflection->second.probability)
            {
                ParameterDict reflected = current_;
                reflected.at(reflection->first) = 2 * reflection->second.centre - current_.at(reflection->first);
                return reflected;
            }
            draw -= reflection->second.probability;
        }
    }

    ParameterDict newStep;
    for (ParameterDict::const_iterator it = current_.begin(); it != current_.end(); ++it)
    {
        // If the parameter is fixed, don't change it
        if (fFixedParameters.count(it->first))
            newStep[it->first] = it->second;
        else
            newStep[it->first] = it->second + Rand::Gaus(0, fSigmas.at(it->first));
    }
    return newStep;
}
