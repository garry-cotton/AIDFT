source("auxiliary.R")
require.packages("torch")

SummarizerCNN = torch::nn_module(
  "SummarizerCNN",
  initialize = function(output_size, variant, experiment, calibration_type) {
    
    self$output_size = output_size
    self$variant = variant
    self$experiment = experiment
    self$calibration_type = calibration_type
    self$nn_type = "cnn"
    
    if (variant == "large") {
      filters = list(
        layer2 = 32,
        layer3 = 64,
        layer4 = 128,
        layer5 = 256,
        layer6 = 256)
      fc1_output = 256
      fc2_output = 128
      
    } else {
      filters = list(
        layer2 = 8,
        layer3 = 16,
        layer4 = 32,
        layer5 = 32,
        layer6 = 32)
      fc1_output = 128
      fc2_output = 64
    }
    
    x_height = ifelse(calibration_type == "calibration.1d", 20, 40)
    x_width = 100
    kernel_width = ifelse(variant == "large", x_width / 40, x_width / 20) %>% floor()
    conv_first_kernel_size = c(2, kernel_width)
    conv_second_kernel_size = c(2,3)
    max_pool_kernel_size = c(2,2)
    max_pool_stride = c(2,2)
    first_padding = c(1,1)
    second_padding = c(1,1)
    
    # LAYER 1 #
    self$layer1 = nn_sequential(
      nn_conv2d(
        1, 
        filters$layer2, 
        kernel_size = conv_first_kernel_size, 
        stride = 1, 
        padding = first_padding),
      
      nn_batch_norm2d(
        filters$layer2),
      
      nn_relu(),
      nn_max_pool2d(
        kernel_size = max_pool_kernel_size,
        stride = max_pool_stride))
    
    sizes = c(
      ((x_height + 2*first_padding[1] - conv_first_kernel_size[1] - max_pool_kernel_size[1] + 1) / max_pool_stride[1]) + 1,
      ((x_width + 2*first_padding[2] - conv_first_kernel_size[2] - max_pool_kernel_size[2] + 1) / max_pool_stride[2]) + 1
    ) %>% floor()

    # LAYER 2 #
    self$layer2 = nn_sequential(
      nn_conv2d(
        filters$layer2, 
        filters$layer3, 
        kernel_size = conv_first_kernel_size, 
        stride = 1, 
        padding = first_padding),
      
      nn_batch_norm2d(
        filters$layer3),
      
      nn_relu(),
      nn_max_pool2d(
        kernel_size = max_pool_kernel_size, 
        stride = max_pool_stride))
    
    sizes = c(
      ((sizes[1] + 2*first_padding[1] - conv_first_kernel_size[1] - max_pool_kernel_size[1] + 1) / max_pool_stride[1]) + 1,
      ((sizes[2] + 2*first_padding[2] - conv_first_kernel_size[2] - max_pool_kernel_size[2] + 1) / max_pool_stride[2]) + 1
    ) %>% floor()    
    
    # LAYER 3 #
    self$layer3 = nn_sequential(
      nn_conv2d(
        filters$layer3,
        filters$layer4, 
        kernel_size = conv_first_kernel_size, 
        stride = 1, 
        padding = first_padding),
      
      nn_batch_norm2d(
        filters$layer4),
      
      nn_relu(),
      nn_max_pool2d(
        kernel_size = max_pool_kernel_size, 
        stride = max_pool_stride))
    
    sizes = c(
      ((sizes[1] + 2*first_padding[1] - conv_first_kernel_size[1] - max_pool_kernel_size[1] + 1) / max_pool_stride[1]) + 1,
      ((sizes[2] + 2*first_padding[2] - conv_first_kernel_size[2] - max_pool_kernel_size[2] + 1) / max_pool_stride[2]) + 1
    ) %>% floor()

    # LAYER 4 #
    self$layer4 = nn_sequential(
      nn_conv2d(
        filters$layer4, 
        filters$layer5, 
        kernel_size = conv_second_kernel_size,
        stride = 1, 
        padding = second_padding),
      
      nn_batch_norm2d(
        filters$layer5),
      
      nn_relu(),
      nn_max_pool2d(
        kernel_size = max_pool_kernel_size, 
        stride = max_pool_stride))

    sizes = c(
      ((sizes[1] + 2*second_padding[1] - conv_second_kernel_size[1] - max_pool_kernel_size[1] + 1) / max_pool_stride[1]) + 1,
      ((sizes[2] + 2*second_padding[2] - conv_second_kernel_size[2] - max_pool_kernel_size[2] + 1) / max_pool_stride[2]) + 1
    ) %>% floor()

    # LAYER 5 #
    self$layer5 = nn_sequential(
      nn_conv2d(
        filters$layer5, 
        filters$layer6, 
        kernel_size = conv_second_kernel_size, 
        stride = 1, 
        padding = second_padding),
      nn_batch_norm2d(
        filters$layer6),
      
      nn_relu(),
      nn_max_pool2d(
        kernel_size = max_pool_kernel_size, 
        stride = max_pool_stride))
    
    sizes = c(
      ((sizes[1] + 2*second_padding[1] - conv_second_kernel_size[1] - max_pool_kernel_size[1] + 1) / max_pool_stride[1]) + 1,
      ((sizes[2] + 2*second_padding[2] - conv_second_kernel_size[2] - max_pool_kernel_size[2] + 1) / max_pool_stride[2]) + 1
    ) %>% floor()
    
    flattened_size = floor(filters$layer6 * sizes[1] * sizes[2])
    
    # LAYER 6 #
    if (variant == "large") {
      self$fc1 = nn_sequential(
        nn_linear(flattened_size, fc1_output),
        nn_batch_norm1d(fc1_output),
        nn_relu(),
        nn_dropout())
    } else {
      self$fc1 = nn_sequential(
        nn_linear(flattened_size, fc1_output),
        nn_batch_norm1d(fc1_output),
        nn_relu())
    }
    
    # LAYER 7 #  
    if (variant == "large") {
      self$fc2 = nn_sequential(
        nn_linear(fc1_output, fc2_output),
        nn_batch_norm1d(fc2_output),
        nn_relu(),
        nn_dropout())
    } else {
      self$fc2 = nn_sequential(
        nn_linear(fc1_output, fc2_output),
        nn_batch_norm1d(fc2_output),
        nn_relu())
    }
    
    # LAYER 8 #  
    self$fc3 = nn_linear(fc2_output, output_size)
  },
  
  forward = function(x) {
    x = self$layer1(x)
    x = self$layer2(x)
    x = self$layer3(x)
    x = self$layer4(x)
    x = self$layer5(x)
    x = x$flatten(start_dim = 2, end_dim = 4)
    x = self$fc1(x)
    x = self$fc2(x)
    x = self$fc3(x)
    return(x)
  }
)
