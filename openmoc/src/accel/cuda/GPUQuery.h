/**
 * @file GPUQuery.h
 * @brief Routines to check machine for an NVIDIA GPU and print GPU
 *        and CUDA hardware characteristics to the screen.
 * @author May 30, 2013
 * @author William Boyd, MIT, Course 22 (wboyd@mit.edu)
 */


#ifndef GPUQUERY_H_
#define GPUQUERY_H_

// #ifdef __cplusplus
// #ifdef SWIG
// #include "Python.h"
// #endif
// #include "../../log.h"
// #endif

bool machine_contains_gpu();
void attach_gpu(int id=0);
void print_basic_gpu_info();
void print_detailed_gpu_info();
int get_num_threads_per_warp();

/* Cuda error handling macro */
#define getLastCudaError() getLastCudaError_inline(__FILE__, __LINE__)
inline void getLastCudaError_inline(const char* file, const int line) {
  cudaError_t err = cudaGetLastError();

  if (err != cudaSuccess) {
    log_printf(ERROR, "%s:%i getLastCudaError() CUDA error:\n"
        "Error code %i: %s.\n", file, line, static_cast<int>(err),
        cudaGetErrorString(err));
  }
}

/**
 * @brief Print a formatted message to the console.
 * @details If the logging level is ERROR, this function will throw a
 *          runtime exception
 * @param level the logging level for this message
 * @param format variable list of C++ formatted arguments
 */
void log_printf(logLevel level, const char* format, ...) {

  char message[1024];
  std::string msg_string;
  if (level >= log_level) {
    va_list args;

    va_start(args, format);
    vsprintf(message, format, args);
    va_end(args);

    /* Append the log level to the message */
    switch (level) {
    case (DEBUG):
      {
        std::string msg = std::string(message);
        std::string level_prefix = "[  DEBUG  ]  ";

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";

        break;
      }
    case (INFO):
      {
        std::string msg = std::string(message);
        std::stringstream ss;
#ifdef MPIx
        if (rank < 10)
          ss << "[  INFO " << rank << " ]  ";
        else
          ss << "[  INFO " << rank << "]  ";
#else
        ss << "[  INFO   ]  ";
#endif
        std::string level_prefix = ss.str();

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";

        break;
      }
    case (INFO_ONCE):
      {
        if (rank != 0)
          return;

        std::string msg = std::string(message);
        std::string level_prefix = "[  INFO   ]  ";

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";

        break;
      }
    case (NORMAL):
      {
        if (rank != 0)
          return;

        std::string msg = std::string(message);
        std::string level_prefix = "[  NORMAL ]  ";

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";

        break;
      }
    case (NODAL):
      {

        std::string msg = std::string(message);
        std::stringstream ss;
#ifdef MPIx
        if (rank < 10)
          ss << "[  NODE " << rank << " ]  ";
        else
          ss << "[  NODE " << rank << "]  ";
#else
        ss << "[  NORMAL ]  ";
#endif
        std::string level_prefix = ss.str();

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";

        break;
      }

    case (SEPARATOR):
      {
        if (rank != 0)
          return;
        std::string pad = std::string(line_length, separator_char);
        std::string prefix = std::string("[SEPARATOR]  ");
        std::stringstream ss;
        ss << prefix << pad << "\n";
        msg_string = ss.str();
        break;
      }
    case (HEADER):
      {
        if (rank != 0)
          return;
        int size = strlen(message);
        int halfpad = (line_length - 4 - size) / 2;
        std::string pad1 = std::string(halfpad, header_char);
        std::string pad2 = std::string(halfpad +
                           (line_length - 4 - size) % 2, header_char);
        std::string prefix = std::string("[  HEADER ]  ");
        std::stringstream ss;
        ss << prefix << pad1 << "  " << message << "  " << pad2 << "\n";
        msg_string = ss.str();
        break;
      }
    case (TITLE):
      {
        if (rank != 0)
          return;
        int size = strlen(message);
        int halfpad = (line_length - size) / 2;
        std::string pad = std::string(halfpad, ' ');
        std::string prefix = std::string("[  TITLE  ]  ");
        std::stringstream ss;
        ss << prefix << std::string(line_length, title_char) << "\n";
        ss << prefix << pad << message << pad << "\n";
        ss << prefix << std::string(line_length, title_char) << "\n";
        msg_string = ss.str();
        break;
      }
    case (WARNING):
      {
        std::string msg = std::string(message);
        std::string level_prefix = "[ WARNING ]  ";

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";

        break;
      }
    case (WARNING_ONCE):
      {
        if (rank != 0)
          return;

        std::string msg = std::string(message);
        std::string level_prefix = "[ WARNING ]  ";

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";

        break;
      }
    case (CRITICAL):
      {
        std::string msg = std::string(message);
        std::string level_prefix = "[ CRITICAL]  ";

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";

        break;
      }
    case (RESULT):
      {
        if (rank != 0)
          return;
        std::string msg = std::string(message);
        std::string level_prefix = "[  RESULT ]  ";

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";

        break;
      }
    case (UNITTEST):
      {
        std::string msg = std::string(message);
        std::string level_prefix = "[   TEST  ]  ";

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";

        break;
      }
    case (ERROR):
      {
        /* Create message based on runtime error stack */
        std::string msg = std::string(message);
        std::string level_prefix = "";

        /* If message is too long for a line, split into many lines */
        if (int(msg.length()) > line_length)
          msg_string = create_multiline_msg(level_prefix, msg);

        /* Puts message on single line */
        else
          msg_string = level_prefix + msg + "\n";
      }
    }

    /* If this is our first time logging, add a header with date, time */
    if (!logging) {

      /*
      if (rank != 0)
        return;
      */

      /* If output directory was not defined by user, then log file is
       * written to a "log" subdirectory. Create it if it doesn't exist */
      if (output_directory.compare(".") == 0)
        set_output_directory((char*)".");

      /* Write the message to the output file */
      std::ofstream log_file;
      log_file.open((output_directory + "/log/" + log_filename).c_str(),
                   std::ios::app);

      /* Append date, time to the top of log output file */
      time_t rawtime;
      struct tm * timeinfo;
      time (&rawtime);
      timeinfo = localtime (&rawtime);
      log_file << "Current local time and date: " << asctime(timeinfo);
      logging = true;

      log_file.close();
    }

    /* Write the log message to the log_file */
    std::ofstream log_file;
    log_file.open((output_directory + "/log/" + log_filename).c_str(),
                  std::ios::app);
    log_file << msg_string;
    log_file.close();

    /* Write the log message to the shell */
    if (level == ERROR) {
      omp_set_lock(&log_error_lock);
#ifdef MPIx
      if (_MPI_present) {
        printf("%s", "[  ERROR  ]  ");
        printf("%s", &msg_string[0]);
        fflush(stdout);
        MPI_Abort(_MPI_comm, 0);
      }
#endif
      omp_unset_lock(&log_error_lock);
      throw std::logic_error(&msg_string[0]);
    }
    else {
     //Note lock output in Python build for thread safety
#ifdef SWIG
      omp_set_lock(&log_error_lock);
#endif
      printf("%s", &msg_string[0]);
      fflush(stdout);
#ifdef SWIG
      omp_unset_lock(&log_error_lock);
#endif
    }
  }
}




#endif /* GPUQUERY_H_ */
