function [head,obs]=ReadObsData(a)
% version history *********************************************************
% 2017/05/12
% 增加了第一个if语句"if a==0"，用于提示说明是移动站或基准站
% 增加了两个量"HeadODat.TimeStart=[year,month,day,hour,minute,second];"
% 增加了两个量"HeadODat.TimeEnd=[year,month,day,hour,minute,second];"
% 2017/05/17
% 增加了信号失锁标志LLI，只针对载波观测量L1的信号失锁标志
% 增加了ObsODat(t).LLI(1,k)=stempNumLLI;
% 2017/05/24
% 增加了判断，使得可以自动处理超过12个卫星的历元
% 增加为 if(ObsODat(t).SatSum <= 12)和 if(ObsODat(t).SatSum > 12)
% version history *********************************************************


%读取接收机观测数据文件*******************************************************
% HeadODat :a structure stores header information if o-file
% .ApproXYZ[3];              approximate coordinate（接收机近似坐标）
% .interval;                 intervals of two adjacent epochs（两相邻历元的间隔）
% .SiteName;                 point name（测站名称）
% .Ant_H;                    antenna height（天线高度）
% .Ant_E;                    east offset of the antenna center（天线东向偏心）
% .Ant_N;                    north offset of then antenna center（天线北向偏心）
% .TimeOB;                   first epoch time in modifuied Julian time（第一个历元文件时间，用儒略日时间表示）
% .TimeOE;                   last epoch time in modifuied Julian time（最后一个历元文件时间，用儒略日时间表示）
% .SumOType;                 number of types of observables（可用观测量类型的数量）
% .SumOO[SumOType];          type of observables
% 0-L1,1-L2,2-C1,3-P1,4-P2,5-D1,6-D2,（可用观测量类型）

%ObsODat :a structure stores observables by one and one epoch
% .TimeOEpp[2];              reciever time of epoch
% .SatSum;                   number of satellites
% .SatCode[SatSum];          satellites' PRN
% .Obs_FreL1[SatSum];
% .Obs_FreL2[SatSum];
% .Obs_RangeC1[SatSum];
% .Obs_RangeP1[SatSum];
% .Obs_RangeP2[SatSum];
% *************************************************************************
    if a==0
        [fname,fpath]=uigetfile('*.*','选择移动站O文件');
    else
        [fname,fpath]=uigetfile('*.*','选择基准站O文件');
    end
    O_filename=strcat(fpath,fname);

    fid1=fopen(O_filename,'rt');
    if (fid1==-1)
        msgbox('file invalide','warning','warn');
        return;
    end
    %将文件头数据存入结构体HeadODat中
    t=0;
    while(t<100)
        s=fgets(fid1);
        t=t+1;%t标记头文件行数
        L=size(s,2);
        if L<81
            s(L+1:81)=' ';%用空格补齐一行中没有数据的地方，使每一行都是81个字符
        end

        instrS=s(61:81);
        %接收机近似坐标
        if strncmp(instrS,'APPROX POSITION XYZ',19)
            HeadODat.ApproXYZ=zeros(1,3);
            HeadODat.ApproXYZ(1,1)=str2num(s(1:14));
            HeadODat.ApproXYZ(1,2)=str2num(s(15:28));
            HeadODat.ApproXYZ(1,3)=str2num(s(29:42));
        %历元间隔;
        elseif strncmp(instrS,'INTERVAL',8)
            HeadODat.interval=str2num(s(5:11));
        %测站名称
        elseif strncmp(instrS,'MARKER NAME',11)
            HeadODat.SiteName=s(1:4)
        %天线高度的偏心
        elseif strncmp(instrS,'ANTENNA: DELTA H/E/N',20)
            HeadODat.Ant_H=str2num(s(1:14));
            HeadODat.Ant_E=str2num(s(15:28));
            HeadODat.Ant_N=str2num(s(29:42));
        %第一个历元时间
        elseif strncmp(instrS,'TIME OF FIRST OBS',17)
            year=str2num(s(1:6));
            month=str2num(s(7:12));
            day=str2num(s(13:18));
            hour=str2num(s(19:24));
            minute=str2num(s(25:30));
            second=str2num(s(31:42));
            HeadODat.TimeStart=[year,month,day,hour,minute,second];
            HeadODat.TimeOB=TimetoJD(year-2000,month,day,hour,minute,second);
        %最后一个历元时间
        elseif strncmp(instrS,'TIME OF LAST OBS',16)
            year=str2num(s(1:6));
            month=str2num(s(7:12));
            day=str2num(s(13:18));
            hour=str2num(s(19:24));
            minute=str2num(s(25:30));
            second=str2num(s(31:42));
            HeadODat.TimeEnd=[year,month,day,hour,minute,second];
            HeadODat.TimeOE=TimetoJD(year-2000,month,day,hour,minute,second);
        %观测值类型
        elseif strncmp(instrS,'# / TYPES OF OBSERV',19)
            HeadODat.SumOType=str2num(s(1:6));%观测值有几种类型（伪距、载波相位和S1）
            HeadODat.SumOO=ones(1,HeadODat.SumOType)*-1;
            for k=1:HeadODat.SumOType
                f=s(k*6+5:k*6+6);
               x=strcmp(f,'C1')
                if strcmp(f,'L1')
                    HeadODat.SumOO(1,k)=0;
                elseif strcmp(f,'L2')
                    HeadODat.SumOO(1,k)=1;
                elseif strcmp(f,'C1')
                        HeadODat.SumOO(1,k)=2;
                elseif strcmp(f,'P1')
                        HeadODat.SumOO(1,k)=3;
                elseif strcmp(f,'P2')
                        HeadODat.SumOO(1,k)=4;
                elseif strcmp(f,'D1')
                        HeadODat.SumOO(1,k)=5;
                elseif strcmp(f,'D2')
                        HeadODat.SumOO(1,k)=6;
                end
            end
        %头文件结束
       elseif strncmp(instrS,'END OF HEADER',13)
            break;
       else
            continue;
       end
   end



   %观测数据结构体%观测数据结构体
        t=0;
   while ~feof(fid1)
        %每个历元的第一行数据：时间和观测到的卫星号
        s=fgets(fid1);
        t=t+1;
        year=str2num(s(1:3));
        month=str2num(s(4:6));
        day=str2num(s(7:9));
        hour=str2num(s(10:12));
        minute=str2num(s(13:15));
        second=str2num(s(16:26));
        %历元时间
        ObsODat(t).TimeOEp=[year,month,day,hour,minute,second];

        ObsODat(t).TimeOEpp=TimetoJD(year,month,day,hour,minute,second);
        %本历元观测到的卫星数目
        ObsODat(t).SatSum=str2num(s(30:32));
        %本历元观测到的卫星号
        ObsODat(t).SatCode=zeros(1,ObsODat(t).SatSum);
        ObsODat(t).Obs_FreL1=zeros(1,ObsODat(t).SatSum);
        ObsODat(t).Obs_FreL2=zeros(1,ObsODat(t).SatSum);
        ObsODat(t).Obs_RangeC1=zeros(1,ObsODat(t).SatSum);
        ObsODat(t).Obs_RangeP1=zeros(1,ObsODat(t).SatSum);
        ObsODat(t).Obs_RangeP2=zeros(1,ObsODat(t).SatSum);
        ObsODat(t).LLI=zeros(1,ObsODat(t).SatSum);
        if(ObsODat(t).SatSum <= 12)
            for k=1:ObsODat(t).SatSum
                f=s(31+k*3:32+k*3);
                ObsODat(t).SatCode(1,k)=str2num(f);
            end
        end
        if (ObsODat(t).SatSum > 12)
            for k=1:12
                f=s(31+k*3:32+k*3);
                ObsODat(t).SatCode(1,k)=str2num(f);
            end
            s=fgets(fid1);
            for k=1:ObsODat(t).SatSum-12
                f=s(31+k*3:32+k*3);
                ObsODat(t).SatCode(1,k+12)=str2num(f);
            end
        end

        %每个历元的观测数据，按卫星号先后顺序行存放
        for k=1:ObsODat(t).SatSum
            s=fgets(fid1);
            %判断一颗卫星的观测数据是否分行存储（分为两行），再多读一行
            if HeadODat.SumOType>5
                sg=fgets(fid1);
                s=strcat(s,sg);
            end
            L=size(s,2);%统计s字符串中总的字符个数
            %补齐数据长度
            if L<HeadODat.SumOType*16
                s(L+1:HeadODat.SumOType*16)=' ';%把该卫星号对应的一行中没有数据的地方用空格补齐
            end


            %对观测量进行判断所属类型，并存储到对应的数组中
            for j=1:HeadODat.SumOType
                stemp=s(j*16-15:j*16-2);% stemp 得到每一列类型的一个数据比如L1的     -6794.564 7
                stempLLI=s(j*16);%得到信号失锁标志
                stemp=deblank(stemp);%只删除尾部的空格
                stempLLI=deblank(stempLLI);
                if isempty(stemp)
                    continue;
                end
                if isempty(stempLLI)
                    stempNumLLI=0;
                else
                    stempNumLLI=str2num(stempLLI);
                end
                stempNum=str2num(stemp);
                stempLength=size(stempNum,2);
                if stempLength>1
                    stempNum=stempNum(1,1);
                end
                if HeadODat.SumOO(1,j)==0
                    ObsODat(t).Obs_FreL1(1,k)=stempNum;
                    ObsODat(t).LLI(1,k)=stempNumLLI;%只针对载波相位失锁标志
                elseif HeadODat.SumOO(1,j)==1
                    ObsODat(t).Obs_FreL2(1,k)=stempNum;
                elseif HeadODat.SumOO(1,j)==2
                    ObsODat(t).Obs_RangeC1(1,k)=stempNum;
                elseif HeadODat.SumOO(1,j)==3
                    ObsODat(t).Obs_RangeP1(1,k)=stempNum;
                elseif HeadODat.SumOO(1,j)==4
                    ObsODat(t).Obs_RangeP2(1,k)=stempNum;
                else
                    continue;
                end
            end
            %一颗卫星的所有观测数据存储
        end
        %一个历元的数据存储
   end
    %所有历元的数据存储

    head=HeadODat;
    obs=ObsODat;
    return
