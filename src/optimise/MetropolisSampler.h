#ifndef __OXSX_METROPOLIS_SAMPLER__
#define __OXSX_METROPOLIS_SAMPLER__
#include <MCSampler.h>
#include <ParameterDict.h>
#include <set>

class MetropolisSampler : public MCSampler
{
public:
   const ParameterDict &GetSigmas() const;
   void SetSigmas(const ParameterDict &);

   // Throws std::invalid_argument if this parameter has an active reflection
   void Fix(const std::string &param_);
   void Release(const std::string &param_);

   // Propose param' = 2 * centre - param with the given probability; zero disables it.
   // Replaces any previous reflection for this parameter. Probabilities must be finite,
   // in [0, 1], and sum to at most one; the centre must be finite. A positive probability
   // on a fixed parameter throws std::invalid_argument, as do invalid numeric settings.
   // Leave a positive Gaussian remainder for general continuous posterior exploration.
   void SetReflection(const std::string &param_, double centre_, double probability_);

   // Throws std::invalid_argument, naming the parameter, if an active reflection's
   // parameter is absent from current_. Validation happens before consuming randomness.
   ParameterDict Draw(const ParameterDict &current_);
   inline double CorrectAccParam() { return 0; }

private:
   ParameterDict fSigmas;
   std::set<std::string> fFixedParameters;
   struct ReflectionProposal
   {
      double centre;
      double probability;
   };
   std::map<std::string, ReflectionProposal> fReflections;
};
#endif
