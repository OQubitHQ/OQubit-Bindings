CXX := clang++
AR := llvm-ar

CXXFLAGS := -std=c++17 -Wall -Wextra -Wpedantic
CXX_INCLUDE := -I include -I ../OQubit/include

CXX_BUILD:
	@mkdir -p build/cpp
	@for f in src/*.cpp; do \
		name=$$(basename "$${f%.cpp}"); \
		$(CXX) $(CXXFLAGS) $(CXX_INCLUDE) \
			-c "$$f" -o "build/cpp/$$name.o" || exit 1; \
	done
	$(AR) rcs build/liboqubit_cpp.a build/cpp/*.o