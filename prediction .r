# 设置工作路径
setwd("D:\\课题代码及数据\\宽滞后代码\\宽滞后噪声")

#####library
library(DiceKriging)

phi_opt <- 0.05  # 使用之前确定的最佳噪声水平参数

##################################### Define function ##########################
######acquisition function
fn.utility <- function(selector, training.data, model.result, train.error, model.result.all, vir.data) {
  # Sequential Kriging Optimization（SKO新增部分）
  if(selector == "SKO"){
    lamda <- qnorm(0.75)  # SKO参数
    fn.SKO.ei <- function(model.result, train.error, lamda, model.result.all) {
      epsilon <- train.error[,1]  # 使用传入的噪声方差
      value <- model.result.all[,"mean"] - lamda*model.result.all[,"sd"]
      i1 <- which(value == max(value))  # 找到最优候选点
      SKO <- (model.result[,"mean"] - model.result.all[i1,"mean"])/model.result[,"sd"]
      z <- SKO
      #####epsilon,lamda
      ei.SKO <- (1 - epsilon^0.5/(epsilon + model.result[,"sd"]^2)^(1/2)) * 
                (model.result[,"sd"]*z*pnorm(z) + model.result[,"sd"]*dnorm(z)) 
      ei.SKO <- data.frame(ei.SKO)
      return(ei.SKO)
    }
    EI <- fn.SKO.ei(model.result, train.error, lamda, model.result.all)
    EI <- as.data.frame(EI)
    EI[which(is.na(EI[,1])),1] <- 0  # 处理NA值
  }
  return(EI)
}

##########Kriging model function（保持不变）
fn.gp <- function(training.data.x, training.data.y, virtual.data.x, noise.expe) { 
  set.seed(15) 
  noise <- noise.expe
  m <- km(formula = ~., design = training.data.x, noise.var = noise, 
          response = training.data.y, covtype = "exp")
  set.seed(15) 
  p <- predict(m, data.frame(virtual.data.x), "UK")
  sd <- as.data.frame(p$sd)
  mean <- as.data.frame(p$mean)
  pr <- cbind(mean, sd)
  colnames(pr) <- c("mean", "sd")
  return(pr)
}

################## 使用之前的最佳训练数据（保持不变）
best_train_data <- read.csv("best_train_dataset.csv")
best_test_data <- read.csv("best_test_dataset.csv")

# 准备训练数据（保持不变）
train.x <- best_train_data[, c("c", "rate", "S.H", "H.F", "En", "P.R", "A.Radius", "b")]
train.y <- as.data.frame(best_train_data[,"y"])
colnames(train.y) <- "y"

# 计算噪声水平（保持不变）
noise.sd <- rep(phi_opt * (max(train.y) - min(train.y)), nrow(train.y))
data.train <- cbind(train.x, train.y)
data.train$error <- (noise.sd)^2  # 噪声水平

################# 读取虚拟空间数据（保持不变）
vir <- read.csv("vir1.csv")
vir.comp <- as.data.frame(vir[, 2:ncol(vir)])
vir.x <- as.data.frame(vir[, colnames(train.x)])

# 建模和预测（保持不变）
gp <- fn.gp(train.x, train.y, vir.x, data.train[,"error"])
gp.total <- gp

################# SKO新增部分：计算噪声方差
err.data=as.data.frame(rep((mean(data.train[,"error"]^0.5))^2,nrow(vir.x)))
colnames(err.data) <- "error"

# 计算EI值（改为SKO方法）
EI <- fn.utility("SKO", data.train, gp, err.data, gp.total, vir.x)  # 参数顺序调整
colnames(EI) <- "SKO"

# 组合数据（修改列名）
data.SKO <- cbind(vir.comp, gp, EI)
data.SKO <- data.SKO[order(-data.SKO[,"SKO"]), ]  # 按SKO值排序
data.SKO <- data.SKO[1:10, ]  # 取前10个候选

# 输出SKO值最高的合金
recommended_alloy <- data.SKO[1, ]
print("推荐合金（SKO方法）:")
print(recommended_alloy)

# 保存结果（修改文件名）
write.csv(data.SKO, "2581data.SKO.csv", row.names = FALSE)