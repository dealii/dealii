// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2017 - 2025 by the deal.II authors
//
// This file is part of the deal.II library.
//
// Detailed license information governing the source code and contributions
// can be found in LICENSE.md and CONTRIBUTING.md at the top level directory.
//
// -----------------------------------------------------------------------------

#ifndef dealii_base_parameter_acceptor_h
#define dealii_base_parameter_acceptor_h

#include <deal.II/base/config.h>

#include <deal.II/base/exceptions.h>
#include <deal.II/base/observer_pointer.h>
#include <deal.II/base/parameter_handler.h>

#include <boost/signals2/signal.hpp>

#include <functional>
#include <memory>
#include <mutex>
#include <set>
#include <typeinfo>
#include <utility>
#include <vector>

DEAL_II_NAMESPACE_OPEN

class ParameterAcceptor;

namespace internal
{
  /**
   * Compare operator between two parameter acceptors. Same as std::less applied
   * to the acceptor ids of each instance.
   */
  struct ParameterAcceptorCompare;
} // namespace internal

/**
 * A parameter acceptor base class. This class is used to define a public
 * interface for classes which want to use a single global ParameterHandler to
 * handle parameters. This class declares one static ParameterHandler, and two
 * static functions (declare_all_parameters() and parse_all_parameters()) that
 * manage all of the derived classes.
 *
 * The basic interface provides two subscription mechanisms: a **global
 * subscription mechanism** and a **local subscription mechanism**.
 *
 * The global subscription mechanism is such that whenever an object of a class
 * derived from ParameterAcceptor is created, then a pointer to that
 * object-of-derived-type is registered, together with a path in the parameter
 * file.
 *
 * Such registry is traversed upon invocation of the single function
 * ParameterAcceptor::initialize("file.prm") which in turn calls the method
 * ParameterAcceptor::declare_parameters() for each of the registered classes,
 * reads the file `file.prm` and subsequently calls the method
 * ParameterAcceptor::parse_parameters(), again for each of the registered
 * classes. The method log_info() can be used to extract information about the
 * classes that have been derived from ParameterAcceptor, and that will be
 * parsed when calling ParameterAcceptor::initialize().
 *
 * ParameterAcceptor can be used in three different ways: by overloading the
 * ParameterAcceptor::declare_parameters() and
 * ParameterAcceptor::parse_parameters() methods, by calling its
 * ParameterAcceptor::add_parameter() method for each parameter we want to
 * have, or by constructing a ParameterAcceptorProxy class with your own class,
 * provided that your class implements the @p declare_parameters and
 * @p parse_parameters functions (the first can be a static member in this
 * case).
 *
 * By using the add_parameter method, ParameterAcceptor makes sure that the
 * given parameter is registered in the global parameter handler (by calling
 * ParameterHandler::add_parameter()), at the correct path. If you define all
 * your parameters using the ParameterAcceptor::add_parameter() method, then
 * you don't need to overload any of the virtual methods of this class.
 *
 * If some post processing is required on the parsed values, the user can
 * attach a signal to ParameterAcceptor::declare_parameters_call_back and
 * ParameterAcceptor::parse_parameters_call_back, that are called just after
 * the declare_parameters() and parse_parameters() functions of each derived
 * class. step-69 has an example of doing this.
 *
 * A typical usage of this class is the following:
 *
 * @code
 * // This is your own class, derived from ParameterAcceptor
 * class MyClass : public ParameterAcceptor
 * {
 *   // The constructor of ParameterAcceptor requires a std::string,
 *   // which defines the section name where the parameters of MyClass
 *   // will be stored.
 *   MyClass()
 *     : ParameterAcceptor("Some class name")
 *   {
 *     add_parameter("A param", member_var);
 *   }
 *
 * private:
 *   std::vector<unsigned int> member_var;
 *   ...
 * };
 *
 * int main()
 * {
 *   // Make sure you create your object BEFORE calling
 *   // ParameterAcceptor::initialize()
 *   MyClass class;
 *
 *   // With this call, all derived classes will have their
 *   // parameters initialized
 *   ParameterAcceptor::initialize("file.prm");
 * }
 * @endcode
 *
 * An implementation that uses user defined declare and parse functions is given
 * by the following example:
 *
 * @code
 * // Again your own class, derived from ParameterAcceptor
 * //
 * // If you don't pass anything to the constructor of
 * // ParameterAcceptor, then the class name is used, "MyClass"
 * // in this case
 * class MyClass : public ParameterAcceptor
 * {
 *   virtual void declare_parameters(ParameterHandler &prm)
 *   {
 *     ...
 *   }
 *
 *   virtual void parse_parameters(ParameterHandler &prm)
 *   {
 *     ...
 *   }
 * };
 *
 * int main()
 * {
 *   // Make sure you create your object BEFORE calling
 *   // ParameterAcceptor::initialize()
 *   MyClass class;
 *   ParameterAcceptor::initialize("file.prm");
 *   class.run();
 * }
 * @endcode
 *
 *
 * @anchor ParameterAcceptorMaterials
 * <h3>Subsections determined by the input</h3>
 *
 * Suppose that a parameter file lists the material ids used in a mesh
 * and gives the density of each material in a separate subsection.
 * The list determines which subsections the program needs to declare.
 *
 * @code
 * subsection Materials
 *   set Material ids = 2, 7
 *
 *   subsection Material 2
 *     set Density = 7850
 *   end
 *
 *   subsection Material 7
 *     set Density = 1000
 *   end
 * end
 * @endcode
 *
 * Register the list with add_preliminary_parameter() and use
 * parse_preliminary_parameters_call_back to declare one subsection per id.
 *
 * @code
 * struct Materials : ParameterAcceptor
 * {
 *   Materials()
 *     : ParameterAcceptor("/Materials")
 *   {
 *     add_preliminary_parameter("Material ids", material_ids);
 *
 *     parse_preliminary_parameters_call_back.connect([this]() {
 *       for (const auto id : material_ids)
 *         {
 *           enter_subsection("Material " + std::to_string(id));
 *           add_parameter("Density", density[id]);
 *           leave_subsection();
 *         }
 *     });
 *   }
 *
 *   std::set<types::material_id>         material_ids = {0};
 *   std::map<types::material_id, double> density;
 * };
 *
 * int main()
 * {
 *   Materials materials;
 *   ParameterAcceptor::initialize("materials.prm");
 * }
 * @endcode
 *
 * In the first pass, initialize() reads only the preliminary parameters.
 * Once all their values are available, it emits
 * parse_preliminary_parameters_call_back. In this example the slot
 * registers the entries for materials 2 and 7. A slot can also construct
 * additional ParameterAcceptor objects.
 *
 * The second pass declares and reads the full set of parameters and
 * calls parse_all_parameters(). At this point `materials.density.at(2)`
 * is 7850 and `materials.density.at(7)` is 1000. A subsection for a
 * material missing from the list would cause an error in this pass.
 * The file can also place the subsections before `Material ids`.
 *
 * <h3>Organizing parameters into subsections</h3>
 *
 * Parameter files can be organised into section/subsection/subsubsection.
 * To do so, the std::string passed to ParameterAcceptor within the
 * constructor of the derived class needs to contain the separator "/".
 * In fact, "first/second/third/My Class" will organize the parameters
 * as follows
 *
 * @code
 * subsection first
 *   subsection second
 *     subsection third
 *       subsection My Class
 *        ... # all the parameters
 *       end
 *     end
 *   end
 * end
 * @endcode
 *
 * In the following examples, we propose some use cases with increasing
 * complexities.
 *
 * MyClass is derived from ParameterAcceptor and has a
 * member object that is derived itself from ParameterAcceptor.
 * @code
 * class MyClass : public ParameterAcceptor
 * {
 *   MyClass (std::string name);
 *   virtual void declare_parameters(ParameterHandler &prm);
 * private:
 *   SomeParsedClass<dim> my_subclass;
 *   ...
 * };
 *
 * MyClass::MyClass(std::string name)
 *   : ParameterAcceptor(name)
 *   , my_subclass("Forcing term")
 * {}
 *
 * void MyClass::declare_parameters(ParameterHandler &prm)
 * {
 *   // many add_parameter(...);
 * }
 *
 * ...
 *
 * int main()
 * {
 *   MyClass mc("My Class");
 *   ParameterAcceptor::initialize("file.prm");
 * }
 * @endcode
 *
 * In this case, the structure of the parameters will be
 * @code
 * subsection Forcing term
 * ... #parameters of SomeParsedClass
 * end
 * subsection My class
 * ... #all the parameters of MyClass defined in declare_parameters
 * end
 * @endcode
 *
 * Now suppose that in the main file we need two or more objects of MyClass
 * @code
 * int main()
 * {
 *   MyClass ca("Class A");
 *   MyClass cb("Class B");
 *   ParameterAcceptor::initialize("file.prm");
 * }
 * @endcode
 *
 * What we will read in the parameter file looks like
 * @code
 * subsection Class A
 * ...
 * end
 * subsection Class B
 * ...
 * end
 * subsection Forcing term
 * ...
 * end
 * @endcode
 * Note that there is only one section "Forcing term", this is because
 * both objects have defined the same name for the section of their
 * SomeParsedClass. There are two strategies to change this behavior. The
 * first one (not recommended) would be to change the name of the section
 * of SomeParsedClass such that it contains also the string passed to
 * the constructor of MyClass:
 * @code
 * MyClass::MyClass(std::string name)
 *  : ParameterAcceptor(name)
 *  , my_subclass(name+" --- forcing term")
 * {}
 * @endcode
 *
 * The other way to proceed (recommended) is to use exploit the
 * /section/subsection approach **in the main class**.
 * @code
 * int main()
 * {
 *   MyClass ca("/Class A/Class");
 *   MyClass cb("/Class B/Class");
 *   ParameterAcceptor::initialize("file.prm");
 * }
 * @endcode
 * Now, in the parameter file we can find
 * @code
 * subsection Class A
 *   subsection Class
 *   ...
 *   end
 *   subsection Forcing term
 *   ...
 *   end
 * end
 * subsection Class B
 *   subsection Class
 *   ...
 *   end
 *   subsection Forcing term
 *   ...
 *   end
 * end
 * @endcode
 *
 * Note the "/" at the begin of the string name. This is interpreted by
 * ParameterAcceptor like the root folder in Unix systems. The sections "Class
 * A" and "Class B" will not be nested under any section. On the other hand, if
 * the string does not begin with a "/" as in the previous cases the section
 * will be created **under the current path**, which depends on the previously
 * defined sections/subsections/subsubsections. Indeed, the section "Forcing
 * term" is nested under "Class A" or "Class B". To make things more clear.
 * let's consider the following two examples
 *
 * @code
 * int main()
 * {
 *   MyClass ca("/Class A/Class");
 *   MyClass cb("Class B/Class");
 *   ParameterAcceptor::initialize("file.prm");
 * }
 * @endcode
 * The parameter file will have the following structure
 * @code
 * subsection Class A
 *   subsection Class
 *   ...
 *   end
 *   subsection Forcing term
 *   ...
 *   end
 *   subsection Class B
 *     subsection Class
 *     ...
 *     end
 *     subsection Forcing term
 *     ...
 *     end
 *   end
 * end
 * @endcode
 *
 * If instead one of the paths ends with "/" instead of just
 * a name of the class, subsequent classes will interpret this as
 * a full path, interpreting the class name as a directory name:
 * @code
 * int main()
 * {
 *   MyClass ca("/Class A/Class/");
 *   MyClass cb("Class B/Class");
 *   ParameterAcceptor::initialize("file.prm");
 * }
 * @endcode
 * The parameter file will have the following structure
 * @code
 * subsection Class A
 *   subsection Class
 *      ...
 *      subsection Forcing term
 *      ...
 *      end
 *      subsection Class B
 *          subsection Class
 *          ...
 *          end
 *          subsection Forcing term
 *          ...
 *          end
 *      end
 *   end
 * end
 * @endcode
 *
 * Different threads may construct independent objects with distinct absolute
 * section paths and register their parameters via add_parameter(). Relative
 * paths depend on the previously constructed object, so construct objects
 * that rely on this ordering sequentially. Use acquire_lock() for direct
 * access to #prm during concurrent registration. Do not call clear() while
 * registering parameters.
 *
 * Finish constructing all objects before calling initialize(),
 * declare_all_parameters(), or parse_all_parameters(). These functions
 * invoke callbacks on the registered objects. Keep the objects alive and
 * do not register parameters, access #prm from another thread, or call
 * clear() during these operations.
 *
 * If you pass an empty name, the boost::core::demangle() function is used to
 * fill the section name with a human readable version of the class name
 * itself.
 *
 * See the tutorial program step-60 for an example on how to use this class.
 */
class ParameterAcceptor : public EnableObserverPointer
{
public:
  /**
   * The constructor adds derived classes to the list of acceptors. If
   * a section name is specified, then this is used to scope the
   * parameters in the given section, otherwise a pretty printed
   * version of the derived class is used.
   */
  ParameterAcceptor(const std::string &section_name = "");

  /**
   * Get the acceptor id of this object.
   */
  unsigned int
  get_acceptor_id() const;

  /**
   * Destructor.
   */
  virtual ~ParameterAcceptor() override;

  /**
   * Process any parameters registered with add_preliminary_parameter().
   * Then call declare_all_parameters(), read the parameters from `filename`
   * if it is nonempty, and call parse_all_parameters().
   *
   * If the parameter `filename` is the empty string, then no attempt to read a
   * parameter file is done. This may be useful if you are ok with using
   * default values, and don't want to read external files to use a class
   * derived from ParameterAcceptor.
   *
   * If @p output_filename is not the empty string, then we write the content
   * that was read into the @p output_filename file, using the style specified
   * in @p output_style_for_output_filename. The format of both input and output
   * files are selected using the extensions of the files themselves. This can
   * be either `prm`, `xml`, or `json` for the @p filename, and any of the
   * supported formats for the @p output_filename.
   *
   * If the input file does not exist, a default one with the same name is
   * created for you following the style specified in
   * @p output_style_for_filename, and an exception is thrown.
   *
   * By default, the file format used to write the files is deduced from
   * the extension of the file names. If the corresponding
   * ParameterHandler::OutputStyle specifies a format specification, this must
   * be compatible with the file extension, or an exception will be thrown.
   *
   * If the extension is not recognized, and you do not specify a format in the
   * corresponding ParameterHandler::OutputStyle, an assertion is thrown.
   *
   * @param filename Input file name
   * @param output_filename Output file name
   * @param output_style_for_output_filename How to write the output file
   * @param prm The ParameterHandler to use
   * @param output_style_for_filename How to write the default input file if it
   * does not exist
   */
  static void
  initialize(const std::string &filename        = "",
             const std::string &output_filename = "",
             const ParameterHandler::OutputStyle
               output_style_for_output_filename      = ParameterHandler::Short,
             ParameterHandler                   &prm = ParameterAcceptor::prm,
             const ParameterHandler::OutputStyle output_style_for_filename =
               ParameterHandler::DefaultStyle);

  /**
   * Process any parameters registered with add_preliminary_parameter().
   * Then call declare_all_parameters(), read the parameters from
   * @p input_stream in `prm` format, and call parse_all_parameters().
   * With preliminary parameters, the remaining input is buffered so that
   * this function also works with streams that cannot be rewound.
   *
   * An exception is thrown if the `input_stream` is invalid.
   *
   * @param input_stream Input stream
   * @param prm The ParameterHandler to use
   */
  static void
  initialize(std::istream     &input_stream,
             ParameterHandler &prm = ParameterAcceptor::prm);


  /**
   * Clear class list and global parameter file.
   */
  static void
  clear();

  /**
   * Derived classes can use this method to declare their parameters.
   * ParameterAcceptor::initialize() calls it for each derived class. The
   * default implementation is empty.
   */
  virtual void
  declare_parameters(ParameterHandler &prm);

  /**
   * Declare parameter call back. This signal is triggered right after
   * declare_parameters() has been called, to allow users to prepare their
   * variables right after parameters have been declared. The default
   * implementation is empty.
   */
  boost::signals2::signal<void()> declare_parameters_call_back;

  /**
   * Signal emitted by initialize() after all preliminary parameters have
   * been read and before declare_all_parameters(). A slot may construct
   * additional ParameterAcceptor objects or register ordinary parameters.
   * The handler is at the same path as on entry to initialize(), so a
   * slot can use add_parameter() directly.
   *
   * There is one preliminary pass. Only objects present at its start
   * receive this signal. Keep those objects alive throughout initialization
   * and retain any newly constructed objects for as long as their parameters
   * are in use. If initialize() is called repeatedly, reuse objects that
   * have already registered their parameters.
   */
  boost::signals2::signal<void()> parse_preliminary_parameters_call_back;

  /**
   * Derived classes can use this method to parse their parameters.
   * ParameterAcceptor::initialize() calls it for each derived class. The
   * default implementation is empty.
   */
  virtual void
  parse_parameters(ParameterHandler &prm);

  /**
   * Parse parameter call back. This function is called at the end of
   * parse_parameters(), to allow users to process their parameters right after
   * they have been parsed. The default implementation is empty.
   *
   * You can use this function, for example, to create a quadrature rule after
   * you have read how many quadrature points you wanted to use from the
   * parameter file.
   */
  boost::signals2::signal<void()> parse_parameters_call_back;

  /**
   * Parse the given ParameterHandler. This function enters the
   * subsection returned by get_section_name() for each derived class,
   * and parses all parameters that were added using add_parameter().
   */
  static void
  parse_all_parameters(ParameterHandler &prm = ParameterAcceptor::prm);

  /**
   * Initialize the global ParameterHandler with all derived classes
   * parameters.This function enters the subsection returned by
   * get_section_name() for each derived class, and declares all parameters
   * that were added using add_parameter().
   */
  static void
  declare_all_parameters(ParameterHandler &prm = ParameterAcceptor::prm);

  /**
   * Return the section name of this class. If a name was provided
   * at construction time, then that name is returned, otherwise it
   * returns the demangled name of this class.
   */
  std::string
  get_section_name() const;

  /**
   * Traverse all registered classes, and figure out what subsections we need to
   * enter.
   */
  std::vector<std::string>
  get_section_path() const;

  /**
   * Add a parameter in the correct path. This method forwards all arguments to
   * the prm.add_parameter() method, after entering the correct section path.
   * By default it uses the ParameterAcceptor::prm variable as
   * ParameterHandler.
   *
   * See the documentation of ParameterHandler::add_parameter() for more
   * information.
   */
  template <typename ParameterType>
  void
  add_parameter(const std::string           &entry,
                ParameterType               &parameter,
                const std::string           &documentation = "",
                ParameterHandler            &prm_          = prm,
                const Patterns::PatternBase &pattern =
                  *Patterns::Tools::Convert<ParameterType>::to_pattern());

  /**
   * Acquire the lock used by add_parameter() and the registry of acceptors.
   * The returned guard releases the lock when it goes out of scope.
   * The same thread may acquire the lock again, so the guard can also cover
   * operations that call add_parameter(). See #prm for direct access.
   */
  [[nodiscard]] static std::scoped_lock<std::recursive_mutex>
  acquire_lock();

  /**
   * Register a parameter as in add_parameter() and make its value available
   * to parse_preliminary_parameters_call_back. Use this function before
   * calling initialize(), for example in the constructor of a derived class.
   * Register the entry only once. It also appears in the complete parameter
   * file and is subject to the same pattern checks as an ordinary entry.
   *
   * If any preliminary parameters are registered for @p prm_, initialize()
   * reads them before the ordinary declaration and parsing steps. Entries
   * omitted from the input retain their current values. With no input file,
   * the signal is emitted using the current values. Without preliminary
   * parameters, initialize() reads the input only once and skips the signal.
   *
   * For example, the constructor in the
   * @ref ParameterAcceptorMaterials "materials example" registers a list
   * of material ids and uses it to declare a density for each material.
   *
   * @code
   * add_preliminary_parameter("Material ids", material_ids);
   *
   * parse_preliminary_parameters_call_back.connect([this]() {
   *   for (const auto id : material_ids)
   *     {
   *       enter_subsection("Material " + std::to_string(id));
   *       add_parameter("Density", density[id]);
   *       leave_subsection();
   *     }
   * });
   * @endcode
   *
   * With `set Material ids = 2, 7`, initialize() reads the two densities
   * from the subsections `Material 2` and `Material 7` in the second pass.
   */
  template <typename ParameterType>
  void
  add_preliminary_parameter(
    const std::string           &entry,
    ParameterType               &parameter,
    const std::string           &documentation = "",
    ParameterHandler            &prm_          = prm,
    const Patterns::PatternBase &pattern =
      *Patterns::Tools::Convert<ParameterType>::to_pattern());

  /**
   * The global parameter handler.
   *
   * During concurrent parameter registration, use acquire_lock() before
   * accessing this handler directly. Keep the guard alive for the entire
   * operation, including any calls that enter and leave subsections.
   * ParameterAcceptor::add_parameter() acquires the lock internally.
   *
   * For example, a constructor that registers an entry directly can use
   * the following code.
   * @code
   * {
   *   const auto lock = ParameterAcceptor::acquire_lock();
   *   prm.enter_subsection("Error");
   *   prm.declare_entry("Tolerance", "1e-8", Patterns::Double(0.0));
   *   prm.leave_subsection();
   * }
   * @endcode
   */
  static ParameterHandler prm;

  /**
   * Add the given @p subsection to the global path stored in this class.
   *
   * This function changes the behavior of enter_my_subsection(), by
   * appending a new subsection to the path stored in this class.
   *
   * This method can be used to split the parameters of this class into
   * subsections, while still maintaining the general behavior of this
   * class.
   *
   * An example usage is given by the following snippet:
   * @code
   * class MyClass : public ParameterAcceptor
   * {
   *   MyClass()
   *     : ParameterAcceptor("Main section")
   *   {
   *     add_parameter("A param", member_var);
   *     enter_subsection("New section");
   *     add_parameter("Another param", another_member_var);
   *     leave_subsection();
   *   }
   *
   * private:
   *   std::vector<unsigned int> member_var = {1,2};
   *   std::map<types::boundary_id, std::string> another_member_var;
   *   ...
   * };
   *
   * int main()
   * {
   *   // ParameterAcceptor::initialize()
   *   MyClass class;
   *
   *   // With this call, all derived classes will have their
   *   // parameters initialized
   *   ParameterAcceptor::initialize("file.prm");
   * }
   * @endcode
   *
   * which will produce a parameter file organized as
   *
   * @code
   * subsection Main section
   *   set A param = 1, 2
   *   subsection New section
   *     set Another param =
   *   end
   * end
   * @endcode
   */
  void
  enter_subsection(const std::string &subsection);

  /**
   * Leave the subsection that was entered by calling the enter_subsection()
   * function.
   */
  void
  leave_subsection();

  /**
   * Make sure we enter the right subsection of the given parameter.
   */
  void
  enter_my_subsection(ParameterHandler &prm);

  /**
   * This function undoes what the enter_my_subsection() function did. It only
   * makes sense if enter_my_subsection() was called on `prm` before this one.
   */
  void
  leave_my_subsection(ParameterHandler &prm);

private:
  /**
   * Read preliminary entries for the selected handler and notify the
   * acceptors registered before the preliminary pass.
   */
  static void
  read_preliminary_parameters(
    ParameterHandler                              &prm,
    const std::function<void(ParameterHandler &)> &read);

  /**
   * Each entry identifies the handler used for the full input and declares
   * the same parameter on the temporary handler for the preliminary pass.
   */
  std::vector<
    std::pair<ParameterHandler *, std::function<void(ParameterHandler &)>>>
    preliminary_parameters;

  /**
   * Get the next free id for this class.
   */
  static unsigned int
  get_next_free_id();

  /**
   * Serialize changes to the registry and parameter registration, including
   * the changes to the current subsection of the parameter handler.
   */
  static std::recursive_mutex registration_mutex;

  /**
   * A set containing the address of all constructed classes of type
   * ParameterAcceptor.
   */
  static std::set<ParameterAcceptor *, internal::ParameterAcceptorCompare>
    class_list;

  /** The id of this specific class instance. */
  const unsigned int acceptor_id;

  /**
   * Separator between sections.
   */
  static const char sep = '/';

protected:
  /** The subsection name for this class. */
  const std::string section_name;

  /** The subsubsections that are currently active. */
  std::vector<std::string> subsections;
};



/**
 * A proxy ParameterAcceptor wrapper for classes that have a static member
 * function @p declare_parameters, and a non virtual @p parse_parameters method.
 *
 * If you cannot or do not want to derive your "parameter accepting" class from
 * ParameterAcceptor, for example if by design you are required to have a
 * static member function @p declare_parameters and a member @p
 * parse_parameters, or if someone has already implemented such a class for
 * you, and only provides you with an API that you cannot modify, then you may
 * be able to use ParameterAcceptor facilities nonetheless, by wrapping your
 * class into ParameterAcceptorProxy.
 *
 * This class implements the public interface of ParameterAcceptor, and at the
 * same time it derives from the template class @p SourceClass, allowing you to
 * register your existing @p SourceClass as a ParameterAcceptor class, without
 * requiring you to explicitly derive your @p SourceClass from
 * ParameterAcceptor.
 *
 * An example usage is given by the following snippet of code, using
 * Functions::ParsedFunction as an example source class:
 *
 * @code
 * ParameterAcceptorProxy<Functions::ParsedFunction<2> > fun("Some function");
 * ParameterAcceptor::initialize("test.prm");
 * @endcode
 *
 * The above snippet of code will initialize ParameterAcceptor::prm with a
 * section "Some function", and will correctly parse and assign to the object
 * `fun` the expression parsed from the file `test.prm`. If non-existent, the
 * program will exit, and generate it for you (here you can see the resulting
 * short text version of the parameter file generated with the above snippet):
 *
 * @code
 * # Parameter file generated with
 * # DEAL_II_PACKAGE_VERSION = 9.0.0-pre
 * subsection Some function
 *   set Function constants  =
 *   set Function expression = 0
 *   set Variable names      = x,y,t
 * end
 * @endcode
 *
 * The resulting `fun` object, is both a ParsedFunction object and a
 * ParameterAcceptor one, allowing you to use it as a replacement of the
 * ParsedFunction class, with automatic declaration and parsing of parameter
 * files.
 *
 * See the tutorial program step-60 for an example on how to use this class.
 */
template <class SourceClass>
class ParameterAcceptorProxy : public SourceClass, public ParameterAcceptor
{
public:
  /**
   * Default constructor. The argument `section_name` is forwarded to the
   * constructor of the ParameterAcceptor class, while all other arguments
   * are passed to the SourceClass constructor.
   */
  template <typename... Args>
  ParameterAcceptorProxy(const std::string &section_name, Args... args);

  /**
   * Overloads the ParameterAcceptor::declare_parameters function, by calling
   * @p SourceClass::declare_parameters with @p prm as an argument.
   */
  virtual void
  declare_parameters(ParameterHandler &prm) override;

  /**
   * Overloads the ParameterAcceptor::parse_parameters function, by calling
   * @p SourceClass::parse_parameters with @p prm as an argument.
   */
  virtual void
  parse_parameters(ParameterHandler &prm) override;
};



// Inline and template functions
template <typename ParameterType>
void
ParameterAcceptor::add_parameter(const std::string           &entry,
                                 ParameterType               &parameter,
                                 const std::string           &documentation,
                                 ParameterHandler            &prm,
                                 const Patterns::PatternBase &pattern)
{
  const auto lock = acquire_lock();
  enter_my_subsection(prm);
  prm.add_parameter(entry, parameter, documentation, pattern);
  leave_my_subsection(prm);
}



template <typename ParameterType>
void
ParameterAcceptor::add_preliminary_parameter(
  const std::string           &entry,
  ParameterType               &parameter,
  const std::string           &documentation,
  ParameterHandler            &prm,
  const Patterns::PatternBase &pattern)
{
  add_parameter(entry, parameter, documentation, prm, pattern);

  // Capture the path while any subsections entered by the caller are active.
  preliminary_parameters.emplace_back(
    &prm,
    [path = get_section_path(),
     entry,
     &parameter,
     pattern = std::shared_ptr<const Patterns::PatternBase>(pattern.clone())](
      ParameterHandler &preliminary) {
      for (const auto &section : path)
        preliminary.enter_subsection(section);
      preliminary.add_parameter(entry, parameter, "", *pattern);
      for (unsigned int i = 0; i < path.size(); ++i)
        preliminary.leave_subsection();
    });
}



template <class SourceClass>
template <typename... Args>
ParameterAcceptorProxy<SourceClass>::ParameterAcceptorProxy(
  const std::string &section_name,
  Args... args)
  : SourceClass(args...)
  , ParameterAcceptor(section_name)
{}



template <class SourceClass>
void
ParameterAcceptorProxy<SourceClass>::declare_parameters(ParameterHandler &prm)
{
  SourceClass::declare_parameters(prm);
}



template <class SourceClass>
void
ParameterAcceptorProxy<SourceClass>::parse_parameters(ParameterHandler &prm)
{
  SourceClass::parse_parameters(prm);
}

DEAL_II_NAMESPACE_CLOSE

#endif
