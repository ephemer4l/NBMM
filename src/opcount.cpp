// opcount.cpp
//
// A library for LD_PRELOAD that counts the ciphertext operations a program performs through HElib. It
// intercepts the exported member functions of helib::Ctxt, counts each call and forwards it to HElib.
// Since HElib is a shared library built with -fPIC, its calls between its own exported functions also
// go through these definitions, so key switchings inside smartAutomorph or multiplyBy are counted too.
//
// Counters:
//   mult        ciphertext-ciphertext multiplications (multiplyBy, multLowLvl) called by the program
//   cmult       plaintext-ciphertext multiplications (every multByConstant overload) called by the program
//   aut         automorphisms called by the program (smartAutomorph, automorph, frobeniusAutomorph)
//   add         ciphertext additions and subtractions called by the program (addCtxt, also via += and -=)
//   keyswitch   key switchings of a ciphertext part, at any depth (keySwitchPart)
//   relin       relinearizations and key switchings after automorphisms, at any depth (reLinearize)
//   rawaut      automorphisms of the ciphertext parts, at any depth (automorph)
//   modswitch   modulus reductions, at any depth (modDownToSet)
// "Called by the program" means at the outermost level: an operation that HElib performs inside another
// counted operation is not counted again in mult, cmult, aut or add.
//
// Environment:
//   OPCOUNT_FILE    file to which the counts are appended when the program exits (default: stderr)
//   OPCOUNT_TIMER   if set, counting starts only when HElib registers a timer whose name begins with this
//                   string, which happens the first time the program starts it (HELIB_NTIMER_START). This
//                   restricts the count to the timed operation of programs that time with HElib's timers,
//                   such as HEMat (timers MatMult and MatMult_new).
//   OPCOUNT_LABEL   a label written in front of the counts

#include <dlfcn.h>

#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace {

// Counters, shared by all threads.
std::atomic<long> c_mult{0}, c_cmult{0}, c_aut{0}, c_add{0}, c_keyswitch{0}, c_relin{0}, c_rawaut{0},
    c_modswitch{0};

// Nesting depth of the counted outermost operations in the current thread.
thread_local int depth = 0;

// Whether counting has started (see OPCOUNT_TIMER).
std::atomic<bool> counting{std::getenv("OPCOUNT_TIMER") == nullptr};

// Looks up the next definition of a mangled symbol, which is HElib's, and stops if there is none.
void* next_symbol(const char* mangled)
{
  void* f = dlsym(RTLD_NEXT, mangled);
  if (f == nullptr) {
    std::fprintf(stderr, "opcount: symbol %s not found\n", mangled);
    std::abort();
  }
  return f;
}

// Raises the nesting depth for the lifetime of the object and counts the call when it is outermost.
struct Outer {
  explicit Outer(std::atomic<long>& counter)
  {
    if (depth == 0 && counting) counter++;
    depth++;
  }
  ~Outer() { depth--; }
};

// Counts a call at any depth.
inline void any(std::atomic<long>& counter)
{
  if (counting) counter++;
}

// Writes the counts when the program exits.
struct Report {
  ~Report()
  {
    const char* path = std::getenv("OPCOUNT_FILE");
    const char* label = std::getenv("OPCOUNT_LABEL");
    FILE* out = path ? std::fopen(path, "a") : stderr;
    if (out == nullptr) return;
    std::fprintf(out,
                 "OPCOUNT label=%s mult=%ld cmult=%ld aut=%ld add=%ld keyswitch=%ld relin=%ld rawaut=%ld "
                 "modswitch=%ld\n",
                 label ? label : "-", c_mult.load(), c_cmult.load(), c_aut.load(), c_add.load(),
                 c_keyswitch.load(), c_relin.load(), c_rawaut.load(), c_modswitch.load());
    if (path) std::fclose(out);
  }
} report;

} // namespace

// Each definition below has the mangled name of a member function of helib::Ctxt (or of the free function
// helib::registerTimer). In the Itanium C++ ABI a member function receives the object as its first
// argument, and a reference argument is passed as a pointer, so these plain functions have the same
// calling convention as the members they replace.
#define FORWARD(name, mangled, counter_stmt, params, args)                                              \
  extern "C" void mangled params                                                                         \
  {                                                                                                      \
    using Fn = void(*) params;                                                                           \
    static Fn real = reinterpret_cast<Fn>(next_symbol(#mangled));                                        \
    counter_stmt;                                                                                        \
    real args;                                                                                           \
  }

// Ciphertext-ciphertext multiplication: multiplyBy(const Ctxt&), multLowLvl(const Ctxt&, bool).
FORWARD(multiplyBy, _ZN5helib4Ctxt10multiplyByERKS0_, Outer o(c_mult), (void* self, const void* other),
        (self, other))
FORWARD(multLowLvl, _ZN5helib4Ctxt10multLowLvlERKS0_b, Outer o(c_mult),
        (void* self, const void* other, bool destructive), (self, other, destructive))

// Plaintext-ciphertext multiplication: the overloads that take a reference and a double size.
FORWARD(cm_dcrt, _ZN5helib4Ctxt14multByConstantERKNS_9DoubleCRTEd, Outer o(c_cmult),
        (void* self, const void* c, double size), (self, c, size))
FORWARD(cm_zzx, _ZN5helib4Ctxt14multByConstantERKN3NTL3ZZXEd, Outer o(c_cmult),
        (void* self, const void* c, double size), (self, c, size))
FORWARD(cm_vec, _ZN5helib4Ctxt14multByConstantERKN3NTL3VecIlEEd, Outer o(c_cmult),
        (void* self, const void* c, double size), (self, c, size))
// The overloads that take one reference or one long.
FORWARD(cm_zz, _ZN5helib4Ctxt14multByConstantERKN3NTL2ZZE, Outer o(c_cmult), (void* self, const void* c),
        (self, c))
FORWARD(cm_enc, _ZN5helib4Ctxt14multByConstantERKNS_11EncodedPtxtE, Outer o(c_cmult),
        (void* self, const void* c), (self, c))
FORWARD(cm_fat, _ZN5helib4Ctxt14multByConstantERKNS_14FatEncodedPtxtE, Outer o(c_cmult),
        (void* self, const void* c), (self, c))
FORWARD(cm_fatbgv, _ZN5helib4Ctxt14multByConstantERKNS_18FatEncodedPtxt_BGVE, Outer o(c_cmult),
        (void* self, const void* c), (self, c))
FORWARD(cm_arr, _ZN5helib4Ctxt14multByConstantERKNS_9PtxtArrayE, Outer o(c_cmult),
        (void* self, const void* c), (self, c))
FORWARD(cm_long, _ZN5helib4Ctxt14multByConstantEl, Outer o(c_cmult), (void* self, long c), (self, c))

// Automorphisms called by the program, and automorphisms of the parts at any depth.
FORWARD(smartAutomorph, _ZN5helib4Ctxt14smartAutomorphEl, Outer o(c_aut), (void* self, long k), (self, k))
FORWARD(frobenius, _ZN5helib4Ctxt18frobeniusAutomorphEl, Outer o(c_aut), (void* self, long j), (self, j))
FORWARD(automorph, _ZN5helib4Ctxt9automorphEl, Outer o(c_aut); any(c_rawaut), (void* self, long k),
        (self, k))

// Additions called by the program.
FORWARD(addCtxt, _ZN5helib4Ctxt7addCtxtERKS0_b, Outer o(c_add),
        (void* self, const void* other, bool negative), (self, other, negative))

// Key switching, relinearization and modulus reduction at any depth.
FORWARD(keySwitchPart, _ZN5helib4Ctxt13keySwitchPartERKNS_8CtxtPartERKNS_9KeySwitchE, any(c_keyswitch),
        (void* self, const void* part, const void* w), (self, part, w))
FORWARD(reLinearize, _ZN5helib4Ctxt11reLinearizeEl, any(c_relin), (void* self, long k), (self, k))
FORWARD(modDownToSet, _ZN5helib4Ctxt12modDownToSetERKNS_8IndexSetE, any(c_modswitch),
        (void* self, const void* s), (self, s))

// Starts the count when HElib registers the timer named in OPCOUNT_TIMER. A timer object begins with the
// pointer to its name (class FHEtimer in helib/timing.h).
extern "C" void _ZN5helib13registerTimerEPNS_8FHEtimerE(void* timer)
{
  using Fn = void (*)(void*);
  static Fn real = reinterpret_cast<Fn>(next_symbol("_ZN5helib13registerTimerEPNS_8FHEtimerE"));
  const char* wanted = std::getenv("OPCOUNT_TIMER");
  const char* name = *static_cast<const char* const*>(timer);
  if (wanted != nullptr && name != nullptr && std::strncmp(name, wanted, std::strlen(wanted)) == 0) counting = true;
  real(timer);
}
