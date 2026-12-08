# NuMMFit: N0 evaluation (libtorch, hidden behind a torch-free header) and the ntuple columns.
# Torch flags as the release's PyTorchEvaluator/TransformerEE/model/GNUmakefile.
PACKAGE     := NuMMFit
LIB_TYPE    := shared
LIB         := lib$(PACKAGE)
LIBCXXFILES := $(wildcard *.cxx)
LIBLINK     := -L$(SRT_PRIVATE_CONTEXT)/lib/$(SRT_SUBDIR) -L$(SRT_PUBLIC_CONTEXT)/lib/$(SRT_SUBDIR) -l$(PACKAGE)

include SoftRelTools/standard.mk
include SoftRelTools/arch_spec_root.mk
include SoftRelTools/arch_spec_boost.mk
include SoftRelTools/arch_spec_srproxy.mk
include SoftRelTools/arch_spec_stan.mk
include SoftRelTools/arch_spec_osclib.mk
include SoftRelTools/arch_spec_cafanacore.mk

override CPPFLAGS += -isystem $(LIBTORCH_INC) -I$(GENIE_INC) -I$(GENIE_INC)/GENIE -I$(NUGEN_INC) -I$(NOVARWGT_INC)
override CXXFLAGS += -Wno-variadic-macros

override LIBLIBS += $(LOADLIBES) \
	-L$(SRT_PRIVATE_CONTEXT)/lib/$(SRT_SUBDIR) -L$(SRT_PUBLIC_CONTEXT)/lib/$(SRT_SUBDIR) \
	-lNuMMv1SelVars -lNuMMv1SelCuts -lNDAnaClassifiers -lNDAnanumubarcc_inc \
	-lCAFAnaCore -lCAFAnaVars -lCAFAnaCuts -lCAFAnaWeights -lCAFAnaSysts -l3FlavorAnaVars \
	-L$(NOVARWGT_LIB) -lNOvARwgt \
	-L$(LIBTORCH_LIB) -ltorch_cpu -lc10
