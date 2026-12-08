#pragma once

#include <concepts>
#include <exception>
#include <initializer_list>

#include <Eigen/Dense>

#include <controlpp/Storage.hpp>
#include <controlpp/Vector.hpp>

namespace controlpp{


    /**
     * @brief Polynom
     * 
     * Examples:
     * @code{.cpp}
     *  using namespace controlpp;
     *  Polynom<double, 3> p1; // polynom with 3 statically allocated coefficients grows with operations like multiplications
     *  Polynom<double, Static<3>> p2; // polynom with 3 statically allocated coefficients grows with operations like multiplications
     *  Polynom<double, Bounded<4>> p3;// polynom with 4 statically allocated coefficients, does not grow with operations
     *  Polynom<double, Dynamic>
     * @endcode
     * 
     */
    template<class T, auto Storage>
    class NewPolynom{
        public:
            using value_type = T;
            using vector_type = controlpp::Vector<T, Storage>;
            using size_type = std::size_t;
            using iterator = T*;
            using const_iterator = const T*;
            using reverse_iterator = std::reverse_iterator<iterator>;
            using const_reverse_iterator = std::reverse_iterator<const_iterator>;

        private:

            vector_type vector_;
        public:

            NewPolynom(){
                this->vector_.setZero();
            };

            template<std::convertible_to<T> U>
            NewPolynom(const std::initializer_list<U>& ilist){
                this->assign(ilist);
            }

            template<std::convertible_to<T> U>
            NewPolynom(const U* data, std::size_t size){
                this->assign(data, size);
            }

            template<std::ranges::input_range R>
            requires(!std::is_array_v<std::remove_cvref_t<R>>)
            NewPolynom(R&& range){this->assign(range);}

            template<std::size_t Count>
            NewPolynom(const T (&values)[Count]){this->assign(values);}

            template<class U, int Rows, int Cols>
            requires(Rows == 1 || Cols == 1)
            NewPolynom(const Eigen::Matrix<U, Rows, Cols>& values){this->assign(values);};


            template<std::convertible_to<T> U>
            NewPolynom& operator=(const std::initializer_list<U>& ilist){
                this->assign(ilist);
                return *this;
            }

            template<std::convertible_to<T> U>
            void assign(const std::initializer_list<U>& ilist){
                this->assign(ilist.begin(), ilist.end());
            }

            template<std::convertible_to<T> U>
            void assign(const U* data, std::size_t size){
                this->resize(size);
                std::size_t i = 0;
                for(; (i != this->size()) && (i != size); ++i){
                    this->at(i) = data[i];
                }
                for(; (i != this->size()); ++i){
                    this->at(i) = T(0);
                }
            }

            template<class Itr>
            void assign(Itr first, Itr last){
                this->resize(std::distance(first, last));
                auto this_itr = this->begin();
                for(; (first != last) && (this_itr != this->end()); ++this_itr, (void)++first){
                    *this_itr = *first;
                }
                for(; (this_itr != this->end()); ++this_itr){
                    *this_itr = T(0);
                }
            }

            template<std::ranges::input_range R>
            requires(!std::is_array_v<std::remove_cvref_t<R>>)
            void assign_range(R&& range){this->assign(range.begin(), range.end());}

            template<std::size_t Count>
            void assign(const T (&values)[Count]){this->assign(values, Count);}

            template<class U, int Rows, int Cols>
            requires(Rows == 1 || Cols == 1)
            void assign(const Eigen::Matrix<U, Rows, Cols>& values){this->assign(values.data(), values.size());}

            std::size_t size() const { return this->vector_.size(); }

            std::size_t capacity() const { 
                if constexpr (StorageTraits<Storage>::type == EStorageType::Static){
                    return StorageTraits<Storage>::capacity;
                }else if constexpr (StorageTraits<Storage>::type == EStorageType::Bounded){
                    return StorageTraits<Storage>::capacity;
                }else { // dynamic 
                    return this->size(); // eigen allocates exact sizes for dynamic vectors - change this once a propper dynamic capacity has been implemented
                }   
            }

            void resize(std::size_t n){
                if constexpr (StorageTraits<Storage>::type == EStorageType::Static){
                    if(this->size() < n){
                        throw std::invalid_argument("Controlpp: Cannot resize static storage");
                    }
                    // zero remaining elements
                    for(std::size_t i = n; i < this->size(); ++i){
                        this->at(i) = 0;
                    }
                }else if constexpr (StorageTraits<Storage>::type == EStorageType::Bounded){
                    if(n > this->capacity()){
                        throw std::invalid_argument("Controlpp: Cannot resize bounded storage past its capacity");
                    }
                    this->vector_.resize(n);
                }else { // dynamic 
                    this->vector_.resize(n);
                }
            }

            T& operator[] (std::size_t n) {return this->vector_[n];}
            const T& operator[] (std::size_t n) const {return this->vector_[n];}

            inline T& at(std::size_t n) {return this->vector_[n];}
            inline const T& at(std::size_t n) const {return this->vector_[n];}

            void set_zero(){
                if constexpr (StorageTraits<Storage>::type == EStorageType::Static){
                    this->vector_.setZero();    
                }else if constexpr (StorageTraits<Storage>::type == EStorageType::Bounded){
                    this->resize(1);
                    this->vector_.setZero();
                }else { // dynamic 
                    this->resize(1);
                    this->vector_.setZero();
                }
            }

            vector_type& vector() {return this->vector_;}
            const vector_type& vector() const {return this->vector_;}

            T* begin() {return this->vector_.data();}
            const T* begin() const {return this->vector_.data();}
            const T* cbegin() const {return this->vector_.data();}

            T* end() {return this->begin() + this->size();}
            const T* end() const {return this->begin() + this->size();}
            const T* cend() const {return this->begin() + this->size();}

            reverse_iterator rbegin() noexcept{return reverse_iterator(end());}
            const_reverse_iterator rbegin() const noexcept{return const_reverse_iterator(end());}
            const_reverse_iterator crbegin() const noexcept{return const_reverse_iterator(cend());}

            reverse_iterator rend() noexcept{return reverse_iterator(begin());}
            const_reverse_iterator rend() const noexcept{return const_reverse_iterator(begin());}
            const_reverse_iterator crend() const noexcept{return const_reverse_iterator(cbegin());}

            T* data() {return this->vector_.data();}
            const T* data() const {return this->vector_.data();}

            std::size_t order() const {
                // search first non null element.
                std::size_t i = this->size();
                if(i <= 1){
                    return 0;
                }
                --i; // i is now pointing at the last element instead of past it

                while((i > 1) && (this->at(i) == T(0))){
                    --i;
                }
                if(this->at(i) == T(0)){
                    --i;
                }

                return i;
            }


            /**
             * @brief Sets all values with a smaller magnitude to zero and resizes to fit.
             */
            void trim(const T& value){
                for(T& elem : *this){
                    if(std::abs(elem) < std::abs(value)){
                        elem = T(0);
                    }
                }

                if constexpr (StorageTraits<Storage>::type != EStorageType::Static){
                    this->resize(this->order() + 1);
                }
            }

            template<class U>
            auto eval(const U& x) const -> decltype(T{} * x + T{}){
                using ResultType = decltype(T{} * x + T{});
                ResultType result{};
                for(auto itr = this->crbegin(); itr != this->crend(); ++itr){
                    result = result * x + *itr;
                }
                return result;
            }

            template<class U>
            auto operator()(const U& x) const -> decltype(this->eval(x)){
                return this->eval(x);
            }

            T eval(const T& x){
                T result{};
                for(auto itr = this->crbegin(); itr != this->crend(); ++itr){
                    result = result * x + *itr;
                }
                return result;
            }

            T operator()(const T& x) const {
                return this->eval(x);
            }

    };

    // These supported specializations are explicitly instantiated by the
    // library. Keep other coefficient types and storage sizes header-defined.
#define CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION(T, N) \
    extern template class NewPolynom<T, N>; \
    extern template class NewPolynom<T, Static{N}>

#define CONTROLPP_EXTERN_NEW_POLYNOM_SIZES(T) \
    CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION(T, 1); \
    CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION(T, 2); \
    CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION(T, 3); \
    CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION(T, 4); \
    CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION(T, 5); \
    CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION(T, 6); \
    CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION(T, 7); \
    CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION(T, 8); \
    CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION(T, 9)

    CONTROLPP_EXTERN_NEW_POLYNOM_SIZES(float);
    CONTROLPP_EXTERN_NEW_POLYNOM_SIZES(double);

#undef CONTROLPP_EXTERN_NEW_POLYNOM_SIZES
#undef CONTROLPP_EXTERN_NEW_POLYNOM_INSTANTIATION

} // namespace name
